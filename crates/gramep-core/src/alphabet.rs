//! 2-bit nucleotide codes: A=0, C=1, G=2, T=3 (U is read as T; case is ignored).

/// Marks a byte that is not an unambiguous nucleotide in [`ENCODE`].
pub const AMBIGUOUS: u8 = 4;

/// Lookup table from byte to base code; [`AMBIGUOUS`] for every other byte.
pub static ENCODE: [u8; 256] = build_encode_table();

const fn build_encode_table() -> [u8; 256] {
    let mut table = [AMBIGUOUS; 256];
    table[b'A' as usize] = 0;
    table[b'a' as usize] = 0;
    table[b'C' as usize] = 1;
    table[b'c' as usize] = 1;
    table[b'G' as usize] = 2;
    table[b'g' as usize] = 2;
    table[b'T' as usize] = 3;
    table[b't' as usize] = 3;
    table[b'U' as usize] = 3;
    table[b'u' as usize] = 3;
    table
}

/// Code of `byte`, or `None` when the byte is ambiguous.
#[inline]
pub fn encode(byte: u8) -> Option<u8> {
    let code = ENCODE[byte as usize];
    if code < AMBIGUOUS {
        Some(code)
    } else {
        None
    }
}

/// Upper-case base of `code`. Only the two low bits of `code` are used.
#[inline]
pub fn decode(code: u8) -> u8 {
    b"ACGT"[(code & 3) as usize]
}

/// Code of the complementary base (3 - code for codes 0..=3).
#[inline]
pub fn complement(code: u8) -> u8 {
    code ^ 3
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn encode_upper() {
        assert_eq!(encode(b'A'), Some(0));
        assert_eq!(encode(b'C'), Some(1));
        assert_eq!(encode(b'G'), Some(2));
        assert_eq!(encode(b'T'), Some(3));
    }

    #[test]
    fn encode_u_is_t() {
        assert_eq!(encode(b'U'), Some(3));
        assert_eq!(encode(b'u'), Some(3));
    }

    #[test]
    fn encode_lower_equals_upper() {
        for &(upper, lower) in &[
            (b'A', b'a'),
            (b'C', b'c'),
            (b'G', b'g'),
            (b'T', b't'),
            (b'U', b'u'),
        ] {
            assert_eq!(encode(lower), encode(upper));
        }
    }

    #[test]
    fn encode_ambiguous() {
        for &byte in &[b'N', b'n', b'-', b'R', 0x00, 0xFF, b'>'] {
            assert_eq!(encode(byte), None);
        }
    }

    #[test]
    fn exactly_ten_bytes_are_bases() {
        let count = (0..=255u8).filter(|&b| encode(b).is_some()).count();
        assert_eq!(count, 10);
    }

    #[test]
    fn decode_codes() {
        assert_eq!(decode(0), b'A');
        assert_eq!(decode(1), b'C');
        assert_eq!(decode(2), b'G');
        assert_eq!(decode(3), b'T');
    }

    #[test]
    fn complement_codes() {
        for c in 0..=3 {
            assert_eq!(complement(c), 3 - c);
        }
        assert_eq!(decode(complement(encode(b'A').unwrap())), b'T');
    }
}
