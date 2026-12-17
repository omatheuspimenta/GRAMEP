//! Left-normalisation of small variants.

/// Left-normalises the variant `reference -> alt` at 0-based `pos` of `seq` (one
/// reference contig, upper case). Returns the normalised `(pos, reference, alt)`, or
/// `None` when `reference` is not `seq[pos .. pos + reference.len()]`.
pub fn normalize(
    seq: &[u8],
    mut pos: usize,
    reference: &[u8],
    alt: &[u8],
) -> Option<(usize, Vec<u8>, Vec<u8>)> {
    let end = pos.checked_add(reference.len())?;
    if seq.get(pos..end) != Some(reference) {
        return None;
    }
    if reference == alt {
        return Some((pos, reference.to_vec(), alt.to_vec()));
    }

    let mut r = reference.to_vec();
    let mut a = alt.to_vec();

    loop {
        let mut changed = false;
        if let (Some(&rb), Some(&ab)) = (r.last(), a.last()) {
            if rb == ab {
                r.pop();
                a.pop();
                changed = true;
            }
        }
        if r.is_empty() || a.is_empty() {
            if pos == 0 {
                let &next = seq.get(r.len())?;
                r.push(next);
                a.push(next);
                break;
            }
            pos -= 1;
            let &prev = seq.get(pos)?;
            r.insert(0, prev);
            a.insert(0, prev);
            changed = true;
        }
        if !changed {
            break;
        }
    }

    while r.len() >= 2 && a.len() >= 2 && r.first() == a.first() {
        r.remove(0);
        a.remove(0);
        pos = pos.checked_add(1)?;
    }

    Some((pos, r, a))
}

#[cfg(test)]
mod tests {
    use super::normalize;

    #[test]
    fn repeat_deletion() {
        assert_eq!(
            normalize(b"GGGCACACACTTT", 7, b"CAC", b"C"),
            Some((2, b"GCA".to_vec(), b"G".to_vec()))
        );
    }

    #[test]
    fn repeat_insertion() {
        assert_eq!(
            normalize(b"GGGCACACTTT", 7, b"C", b"CAC"),
            Some((2, b"G".to_vec(), b"GCA".to_vec()))
        );
    }

    #[test]
    fn homopolymer_deletion() {
        let seq = b"GACGGAAACAAAAAACTACG";
        assert_eq!(
            normalize(seq, 13, b"AA", b"A"),
            Some((8, b"CA".to_vec(), b"C".to_vec()))
        );
    }

    #[test]
    fn snp_unchanged() {
        assert_eq!(
            normalize(b"GGGCACACTTT", 3, b"C", b"G"),
            Some((3, b"C".to_vec(), b"G".to_vec()))
        );
    }

    #[test]
    fn trims_common_ends() {
        assert_eq!(
            normalize(b"ACGTACGT", 1, b"CGT", b"CAT"),
            Some((2, b"G".to_vec(), b"A".to_vec()))
        );
    }

    #[test]
    fn contig_start() {
        assert_eq!(
            normalize(b"AAAACGT", 2, b"AA", b"A"),
            Some((0, b"AA".to_vec(), b"A".to_vec()))
        );
    }

    #[test]
    fn reference_mismatch() {
        assert_eq!(normalize(b"ACGT", 1, b"G", b"T"), None);
        assert_eq!(normalize(b"ACGT", 3, b"TT", b"T"), None);
    }
}
