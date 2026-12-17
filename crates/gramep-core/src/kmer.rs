//! Packed k-mers: 2 bits per base, first base in the most significant used bits.

use crate::alphabet::{complement, decode, encode, AMBIGUOUS, ENCODE};
use crate::error::GramepError;

/// Integer width needed for a given k.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Width {
    /// `u64`, 3 ≤ k ≤ 32.
    Narrow,
    /// `u128`, 33 ≤ k ≤ 64.
    Wide,
}

/// Checks k: 3..=32 gives `Narrow`, 33..=64 gives `Wide`, anything else `InvalidK`.
pub fn validate_k(k: usize) -> Result<Width, GramepError> {
    match k {
        3..=32 => Ok(Width::Narrow),
        33..=64 => Ok(Width::Wide),
        _ => Err(GramepError::InvalidK { k }),
    }
}

/// A packed k-mer stored in an unsigned integer.
pub trait KmerBits:
    Copy + Eq + Ord + std::hash::Hash + std::fmt::Debug + Send + Sync + 'static
{
    /// Largest k this type can hold (32 for u64, 64 for u128).
    const MAX_K: usize;
    /// Zero value.
    const ZERO: Self;
    /// Packs `seq` with k = `seq.len()`. `None` if `seq` is empty, longer than
    /// `MAX_K`, or contains an ambiguous byte (per `ENCODE`).
    fn pack(seq: &[u8]) -> Option<Self>;
    /// Upper-case bases of the first `k` packed bases (k is clamped to `MAX_K`).
    fn unpack(self, k: usize) -> String;
    /// Reverse complement of a k-mer of length `k` (k clamped to `MAX_K`).
    fn revcomp(self, k: usize) -> Self;
    /// The numerically smaller of `self` and `self.revcomp(k)`.
    fn canonical(self, k: usize) -> Self;
    /// Shifts the k-mer one base to the left, appends `code` (0..=3) as the last base,
    /// and keeps only the low `2 * k` bits.
    fn roll(self, code: u8, k: usize) -> Self;
    /// Reverse-complement companion of `roll`: shifts right by one base and puts
    /// `complement(code)` in the most significant base position of a k-mer of length `k`.
    fn roll_rc(self, code: u8, k: usize) -> Self;
    /// Packed value of the `len` bases starting at base `start` (0-based) of a k-mer of
    /// size `k`. Returns 0 when `len` is 0 or above 32, or when `start + len > k`.
    fn sub(self, start: usize, len: usize, k: usize) -> u64;
    /// Bytes needed to store a value (8 for `u64`, 16 for `u128`).
    const BYTES: usize;
    /// The value widened to `u128`.
    fn to_u128(self) -> u128;
    /// The value from a `u128` (truncated to the type's width).
    fn from_u128(x: u128) -> Self;
}

macro_rules! impl_kmer_bits {
    ($ty:ty, $max_k:expr) => {
        impl KmerBits for $ty {
            const MAX_K: usize = $max_k;
            const ZERO: Self = 0;
            const BYTES: usize = std::mem::size_of::<$ty>();

            fn pack(seq: &[u8]) -> Option<Self> {
                if seq.is_empty() || seq.len() > Self::MAX_K {
                    return None;
                }
                let mut x: Self = 0;
                for &byte in seq {
                    let code = ENCODE[byte as usize];
                    if code == AMBIGUOUS {
                        return None;
                    }
                    x = (x << 2) | (code as $ty);
                }
                Some(x)
            }

            fn unpack(self, k: usize) -> String {
                let k = k.min(Self::MAX_K);
                let mut out = String::with_capacity(k);
                for i in 0..k {
                    let code = ((self >> (2 * (k - 1 - i))) & 3) as u8;
                    out.push(decode(code) as char);
                }
                out
            }

            fn revcomp(self, k: usize) -> Self {
                let k = k.min(Self::MAX_K);
                let mut x = self;
                let mut r: Self = 0;
                for _ in 0..k {
                    r = (r << 2) | (complement((x & 3) as u8) as $ty);
                    x >>= 2;
                }
                r
            }

            fn canonical(self, k: usize) -> Self {
                self.min(self.revcomp(k))
            }

            fn roll(self, code: u8, k: usize) -> Self {
                let k = k.clamp(1, Self::MAX_K);
                let mask = if 2 * k == <$ty>::BITS as usize {
                    <$ty>::MAX
                } else {
                    ((1 as $ty) << (2 * k)) - 1
                };
                ((self << 2) | (code & 3) as $ty) & mask
            }

            fn roll_rc(self, code: u8, k: usize) -> Self {
                let k = k.clamp(1, Self::MAX_K);
                (self >> 2) | ((complement(code & 3) as $ty) << (2 * (k - 1)))
            }

            fn sub(self, start: usize, len: usize, k: usize) -> u64 {
                let end = match start.checked_add(len) {
                    Some(end) => end,
                    None => return 0,
                };
                if len == 0 || len > 32 || k > Self::MAX_K || end > k {
                    return 0;
                }
                let shift = 2 * (k - end);
                let mask = if len == 32 {
                    u64::MAX
                } else {
                    (1u64 << (2 * len)) - 1
                };
                ((self >> shift) as u64) & mask
            }

            fn to_u128(self) -> u128 {
                self as u128
            }

            fn from_u128(x: u128) -> Self {
                x as $ty
            }
        }
    };
}

impl_kmer_bits!(u64, 32);
impl_kmer_bits!(u128, 64);

/// Iterator over the k-mers of a sequence: yields `(start, kmer)` for every window of
/// length `k` that contains no ambiguous byte, in increasing `start` order.
/// With `canonical = true` each k-mer is the smaller of the forward k-mer and its
/// reverse complement.
pub struct KmerIter<'a, T: KmerBits> {
    seq: &'a [u8],
    k: usize,
    canonical: bool,
    pos: usize,   // index of the next byte to read
    valid: usize, // number of consecutive unambiguous bytes ending at pos - 1
    fwd: T,
    rev: T,
}

impl<'a, T: KmerBits> KmerIter<'a, T> {
    /// A `k` of 0 or above `T::MAX_K` gives an iterator that yields nothing.
    pub fn new(seq: &'a [u8], k: usize, canonical: bool) -> Self {
        Self {
            seq,
            k,
            canonical,
            pos: 0,
            valid: 0,
            fwd: T::ZERO,
            rev: T::ZERO,
        }
    }
}

impl<T: KmerBits> Iterator for KmerIter<'_, T> {
    type Item = (usize, T);

    fn next(&mut self) -> Option<(usize, T)> {
        if self.k == 0 || self.k > T::MAX_K {
            return None;
        }
        while let Some(&byte) = self.seq.get(self.pos) {
            self.pos += 1;
            match encode(byte) {
                None => self.valid = 0,
                Some(code) => {
                    self.fwd = self.fwd.roll(code, self.k);
                    self.rev = self.rev.roll_rc(code, self.k);
                    self.valid = self.valid.saturating_add(1);
                    if self.valid >= self.k {
                        let kmer = if self.canonical {
                            self.fwd.min(self.rev)
                        } else {
                            self.fwd
                        };
                        return Some((self.pos - self.k, kmer));
                    }
                }
            }
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use proptest::prelude::*;

    use super::*;

    fn revcomp_string(s: &str) -> String {
        s.bytes()
            .rev()
            .map(|b| match b {
                b'A' => 'T',
                b'C' => 'G',
                b'G' => 'C',
                b'T' => 'A',
                other => other as char,
            })
            .collect()
    }

    #[test]
    fn pack_known_values() {
        assert_eq!(u64::pack(b"ACGT"), Some(27));
        assert_eq!(u64::pack(b"AAAC"), Some(1));
        assert_eq!(u64::pack(b"GTTT"), Some(191));
        assert_eq!(u64::pack(b"TTTT"), Some(255));

        assert_eq!(u128::pack(b"ACGT"), Some(27));
        assert_eq!(u128::pack(b"AAAC"), Some(1));
        assert_eq!(u128::pack(b"GTTT"), Some(191));
        assert_eq!(u128::pack(b"TTTT"), Some(255));
    }

    #[test]
    fn pack_rejects_ambiguous() {
        assert_eq!(u64::pack(b"ACNT"), None);
        assert_eq!(u64::pack(b""), None);
        let a33 = [b'A'; 33];
        assert_eq!(u64::pack(&a33), None);
        assert_eq!(u128::pack(&a33), Some(0));
    }

    #[test]
    fn revcomp_known() {
        assert_eq!(
            u64::pack(b"AAAC").unwrap().revcomp(4),
            u64::pack(b"GTTT").unwrap()
        );
        let acgt = u64::pack(b"ACGT").unwrap();
        assert_eq!(acgt.revcomp(4), acgt);
    }

    #[test]
    fn canonical_known() {
        assert_eq!(191u64.canonical(4), 1);
    }

    #[test]
    fn sub_matches_pack() {
        let s = b"ACGTTGCAACGGT";
        let k64 = u64::pack(s).unwrap();
        let k128 = u128::pack(s).unwrap();
        for start in 0..13 {
            for len in 1..=(13 - start) {
                let expected = u64::pack(&s[start..start + len]).unwrap();
                assert_eq!(k64.sub(start, len, 13), expected);
                assert_eq!(k128.sub(start, len, 13), expected);
            }
        }
        assert_eq!(k64.sub(0, 0, 13), 0);
        assert_eq!(k64.sub(10, 5, 13), 0);
    }

    #[test]
    fn validate_k_bounds() {
        assert!(matches!(validate_k(2), Err(GramepError::InvalidK { k: 2 })));
        assert_eq!(validate_k(3).unwrap(), Width::Narrow);
        assert_eq!(validate_k(32).unwrap(), Width::Narrow);
        assert_eq!(validate_k(33).unwrap(), Width::Wide);
        assert_eq!(validate_k(64).unwrap(), Width::Wide);
        assert!(matches!(
            validate_k(65),
            Err(GramepError::InvalidK { k: 65 })
        ));
    }

    #[test]
    fn k32_and_k64_roundtrip() {
        let s32 = "ACGTACGTACGTACGTACGTACGTACGTACGT";
        assert_eq!(u64::pack(s32.as_bytes()).unwrap().unpack(32), s32);

        let s64 = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
        assert_eq!(u128::pack(s64.as_bytes()).unwrap().unpack(64), s64);
    }

    #[test]
    fn u128_roundtrip() {
        assert_eq!(u64::BYTES, 8);
        assert_eq!(u128::BYTES, 16);
        for x in [0u64, 1, u64::MAX] {
            assert_eq!(u64::from_u128(x.to_u128()), x);
        }
        for x in [0u128, u128::MAX] {
            assert_eq!(u128::from_u128(x.to_u128()), x);
        }
    }

    fn starts(seq: &[u8], k: usize) -> Vec<usize> {
        KmerIter::<u64>::new(seq, k, false)
            .map(|(start, _)| start)
            .collect()
    }

    fn naive_kmers<T: KmerBits>(seq: &[u8], k: usize, canonical: bool) -> Vec<(usize, T)> {
        let mut out = Vec::new();
        for start in 0..=seq.len().saturating_sub(k) {
            if start + k > seq.len() {
                continue;
            }
            if let Some(x) = T::pack(&seq[start..start + k]) {
                let kmer = if canonical { x.canonical(k) } else { x };
                out.push((start, kmer));
            }
        }
        out
    }

    #[test]
    fn lower_case_and_u() {
        assert_eq!(u64::pack(b"acgu"), Some(27));
    }

    #[test]
    fn iter_acgtac() {
        assert_eq!(starts(b"ACGTAC", 4), [0, 1, 2]);
    }

    #[test]
    fn iter_skips_ambiguous() {
        assert_eq!(starts(b"ACGNACGT", 3), [0, 4, 5]);
    }

    #[test]
    fn iter_lowercase_and_u() {
        let got: Vec<_> = KmerIter::<u64>::new(b"acgu", 4, false).collect();
        assert_eq!(got, [(0, 27)]);
    }

    #[test]
    fn iter_shorter_than_k() {
        assert!(starts(b"ACG", 4).is_empty());
    }

    #[test]
    fn iter_empty() {
        assert!(starts(b"", 4).is_empty());
    }

    #[test]
    fn iter_all_ambiguous() {
        assert!(starts(b"NNNN", 3).is_empty());
    }

    #[test]
    fn iter_invalid_k_is_empty() {
        assert_eq!(KmerIter::<u64>::new(b"ACGTACGT", 0, false).count(), 0);
        assert_eq!(KmerIter::<u64>::new(&[b'A'; 40], 33, false).count(), 0);
    }

    #[test]
    fn iter_wide_k64() {
        let s = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC";
        assert_eq!(s.len(), 70);
        let items: Vec<_> = KmerIter::<u128>::new(s, 64, false).collect();
        assert_eq!(items.len(), 7);
        for (i, &item) in items.iter().enumerate() {
            assert_eq!(item, (i, u128::pack(&s[i..i + 64]).unwrap()));
        }
    }

    #[test]
    fn last_window_included() {
        let seq: Vec<u8> = (0..3200).map(|i| b"ACGT"[(i * 7 + i / 5) % 4]).collect();
        let items: Vec<_> = KmerIter::<u64>::new(&seq, 15, false).collect();
        assert_eq!(items.len(), 3186);
        assert_eq!(items.last().map(|&(start, _)| start), Some(3185));
    }

    proptest! {
        #[test]
        fn roundtrip(
            s32 in "[ACGT]{3,32}",
            s64 in "[ACGT]{3,64}",
        ) {
            prop_assert_eq!(u64::pack(s32.as_bytes()).unwrap().unpack(s32.len()), s32);
            prop_assert_eq!(u128::pack(s64.as_bytes()).unwrap().unpack(s64.len()), s64);
        }

        #[test]
        fn revcomp_involution(
            k32 in 3usize..=32,
            x64 in any::<u64>(),
            k64 in 3usize..=64,
            x128 in any::<u128>(),
        ) {
            let mask64 = if k32 == 32 { u64::MAX } else { (1u64 << (2 * k32)) - 1 };
            let x64 = x64 & mask64;
            prop_assert_eq!(x64.revcomp(k32).revcomp(k32), x64);

            let mask128 = if k64 == 64 { u128::MAX } else { (1u128 << (2 * k64)) - 1 };
            let x128 = x128 & mask128;
            prop_assert_eq!(x128.revcomp(k64).revcomp(k64), x128);
        }

        #[test]
        fn canonical_strand_invariant(s in "[ACGT]{3,64}") {
            let k = s.len();
            let rc = revcomp_string(&s);
            prop_assert_eq!(
                u128::pack(s.as_bytes()).unwrap().canonical(k),
                u128::pack(rc.as_bytes()).unwrap().canonical(k)
            );
            if k <= 32 {
                prop_assert_eq!(
                    u64::pack(s.as_bytes()).unwrap().canonical(k),
                    u64::pack(rc.as_bytes()).unwrap().canonical(k)
                );
            }
        }

        #[test]
        fn matches_naive(
            s64 in "[ACGTN]{0,80}",
            k64 in 3usize..=20,
            s128 in "[ACGTN]{0,150}",
            k128 in 3usize..=64,
            canonical in any::<bool>(),
        ) {
            let b64 = s64.as_bytes();
            let got64: Vec<_> = KmerIter::<u64>::new(b64, k64, canonical).collect();
            prop_assert_eq!(got64, naive_kmers::<u64>(b64, k64, canonical));

            let b128 = s128.as_bytes();
            let got128: Vec<_> = KmerIter::<u128>::new(b128, k128, canonical).collect();
            prop_assert_eq!(got128, naive_kmers::<u128>(b128, k128, canonical));
        }
    }
}
