//! Pure FASTA consensus writer.

use std::fmt::Write as _;

use crate::call::Calls;
use crate::refindex::Reference;

const LINE_WIDTH: usize = 70;

/// Renders `reference` with every event in `calls` carried by strictly more than half
/// of the samples applied, formatted as FASTA wrapped at 70 bases per line.
pub fn render(reference: &Reference, calls: &Calls) -> String {
    let mut out = String::new();
    let n_samples = calls.n_samples as usize;
    let mut next = 0usize;

    for (contig_idx, contig) in reference.contigs().iter().enumerate() {
        while let Some(called) = calls.events.get(next) {
            if (called.event.contig as usize) < contig_idx {
                next += 1;
            } else {
                break;
            }
        }

        let mut seq = Vec::with_capacity(contig.seq.len());
        let mut cursor = 0usize;

        while let Some(called) = calls.events.get(next) {
            if called.event.contig as usize != contig_idx {
                break;
            }
            next += 1;

            if called.samples.len().saturating_mul(2) <= n_samples {
                continue;
            }
            let pos = called.event.pos as usize;
            if pos < cursor {
                continue;
            }
            let Some(end) = pos.checked_add(called.event.reference.len()) else {
                continue;
            };
            let Some(ref_slice) = contig.seq.get(pos..end) else {
                continue;
            };
            if ref_slice != called.event.reference.as_slice() {
                continue;
            }
            if let Some(prefix) = contig.seq.get(cursor..pos) {
                seq.extend_from_slice(prefix);
            }
            seq.extend_from_slice(&called.event.alt);
            cursor = end;
        }

        if let Some(tail) = contig.seq.get(cursor..) {
            seq.extend_from_slice(tail);
        }

        let _ = writeln!(out, ">{}", contig.name);
        for chunk in seq.chunks(LINE_WIDTH) {
            let _ = writeln!(out, "{}", String::from_utf8_lossy(chunk));
        }
    }

    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::call::{CallStats, CalledEvent, Event, EventKind};
    use crate::fasta::for_each_record;
    use crate::testutil::{data, fixture_calls};

    fn sequences(fasta: &str) -> Vec<(String, Vec<u8>)> {
        let mut out: Vec<(String, Vec<u8>)> = Vec::new();
        for line in fasta.lines() {
            if let Some(name) = line.strip_prefix('>') {
                out.push((name.to_string(), Vec::new()));
            } else if let Some((_, seq)) = out.last_mut() {
                seq.extend_from_slice(line.as_bytes());
            }
        }
        out
    }

    fn event_call(
        contig: u32,
        pos: u32,
        reference: &[u8],
        alt: &[u8],
        kind: EventKind,
        samples: Vec<u32>,
    ) -> CalledEvent {
        CalledEvent {
            event: Event {
                contig,
                pos,
                reference: reference.to_vec(),
                alt: alt.to_vec(),
            },
            kind,
            samples,
            aligned: Vec::new(),
            n_kmers: 1,
        }
    }

    #[test]
    fn syn_snp_consensus() {
        let (reference, calls) = fixture_calls("syn_snp");
        let fasta = render(&reference, &calls);
        let recs = sequences(&fasta);
        assert_eq!(recs.len(), 1);
        assert_eq!(recs[0].0, "syn_ref");
        let ref_seq = &reference.contigs()[0].seq;
        let con_seq = &recs[0].1;
        assert_eq!(con_seq.len(), 3200);
        let diffs: Vec<(usize, u8)> = ref_seq
            .iter()
            .zip(con_seq.iter())
            .enumerate()
            .filter_map(|(i, (r, c))| if r != c { Some((i, *c)) } else { None })
            .collect();
        assert_eq!(diffs, vec![(3049, b'C'), (3099, b'G')]);
        for line in fasta.lines().filter(|l| !l.starts_with('>')) {
            assert!(line.len() <= 70);
        }
    }

    #[test]
    fn syn_indel_consensus() {
        let (reference, calls) = fixture_calls("syn_indel");
        let fasta = render(&reference, &calls);
        let recs = sequences(&fasta);
        let mut expected = Vec::new();
        for_each_record(data("syn_indel/variant.fasta"), |id, seq| {
            if id == "s01" {
                expected = seq.to_vec();
            }
            Ok(())
        })
        .unwrap();
        assert!(!expected.is_empty());
        assert_eq!(recs, vec![("syn_ref".to_string(), expected)]);
    }

    #[test]
    fn multi_contig_ids() {
        let path = data("syn_multi/reference.fasta");
        let reference = Reference::load(&path).unwrap();
        let ref_base = reference.contigs()[2].seq[10];
        let alt_base = if ref_base == b'A' { b'C' } else { b'A' };
        let ev = event_call(2, 10, &[ref_base], &[alt_base], EventKind::Snp, vec![0, 1]);
        let calls = Calls {
            events: vec![ev],
            uncovered: Vec::new(),
            signals: Vec::new(),
            sample_names: vec!["s1".into(), "s2".into()],
            n_samples: 2,
            stats: CallStats::default(),
        };
        let fasta = render(&reference, &calls);
        let recs = sequences(&fasta);
        assert_eq!(recs.len(), 3);
        assert_eq!(recs[0].0, "chrA");
        assert_eq!(recs[1].0, "chrB");
        assert_eq!(recs[2].0, "chrC");
        assert_eq!(recs[0].1, reference.contigs()[0].seq);
        assert_eq!(recs[1].1, reference.contigs()[1].seq);
        let mut expected_c = reference.contigs()[2].seq.clone();
        expected_c[10] = alt_base;
        assert_eq!(recs[2].1, expected_c);
    }

    #[test]
    fn half_not_applied() {
        let reference = Reference::from_records(vec![("c1".into(), b"ACGTACGTAC".to_vec())]);
        let calls = Calls {
            events: vec![
                event_call(0, 2, b"G", b"T", EventKind::Snp, vec![0, 1]),
                event_call(0, 5, b"C", b"A", EventKind::Snp, vec![0, 1, 2]),
            ],
            uncovered: Vec::new(),
            signals: Vec::new(),
            sample_names: vec!["s1".into(), "s2".into(), "s3".into(), "s4".into()],
            n_samples: 4,
            stats: CallStats::default(),
        };
        let fasta = render(&reference, &calls);
        let recs = sequences(&fasta);
        assert_eq!(recs, vec![("c1".to_string(), b"ACGTAAGTAC".to_vec())]);
    }

    #[test]
    fn overlap_and_mismatch_skipped() {
        let reference = Reference::from_records(vec![("c1".into(), b"ACGTACGTAC".to_vec())]);
        let calls = Calls {
            events: vec![
                event_call(0, 1, b"CGT", b"C", EventKind::Del, vec![0]),
                event_call(0, 2, b"G", b"A", EventKind::Snp, vec![0]),
                event_call(0, 7, b"A", b"T", EventKind::Snp, vec![0]),
            ],
            uncovered: Vec::new(),
            signals: Vec::new(),
            sample_names: vec!["s1".into()],
            n_samples: 1,
            stats: CallStats::default(),
        };
        let fasta = render(&reference, &calls);
        let recs = sequences(&fasta);
        assert_eq!(recs, vec![("c1".to_string(), b"ACACGTAC".to_vec())]);
    }

    #[test]
    fn line_width() {
        let reference = Reference::from_records(vec![("c1".into(), vec![b'A'; 150])]);
        let calls = Calls {
            events: Vec::new(),
            uncovered: Vec::new(),
            signals: Vec::new(),
            sample_names: Vec::new(),
            n_samples: 0,
            stats: CallStats::default(),
        };
        let fasta = render(&reference, &calls);
        let lines: Vec<&str> = fasta.lines().collect();
        assert_eq!(lines.len(), 4);
        assert_eq!(lines[0], ">c1");
        assert_eq!(lines[1].len(), 70);
        assert_eq!(lines[2].len(), 70);
        assert_eq!(lines[3].len(), 10);
    }

    #[test]
    fn many_contigs_linear() {
        let n = 20_000usize;
        let records = (0..n)
            .map(|i| (format!("c{i}"), b"ACGTACGTAC".to_vec()))
            .collect();
        let reference = Reference::from_records(records);
        let events = (0..n)
            .map(|i| event_call(i as u32, 2, b"G", b"T", EventKind::Snp, vec![0]))
            .collect();
        let calls = Calls {
            events,
            uncovered: Vec::new(),
            signals: Vec::new(),
            sample_names: vec!["s1".into()],
            n_samples: 1,
            stats: CallStats::default(),
        };
        let start = std::time::Instant::now();
        let fasta = render(&reference, &calls);
        assert!(start.elapsed() < std::time::Duration::from_secs(2));
        let recs = sequences(&fasta);
        assert_eq!(recs.len(), n);
        assert!(recs.iter().all(|(_, seq)| seq == b"ACTTACGTAC"));
    }
}
