//! Pure TSV writers for mutation calls, per-sample calls and structural signals.

use std::fmt::Write as _;

use crate::annotate::Feature;
use crate::call::{Calls, Event, EventKind, SignalStatus};
use crate::refindex::Reference;

use super::{contig_name, event_type, sample_name, signal_type};

/// Renders `calls` against `reference` as `mutations.tsv`.
pub fn mutations(reference: &Reference, calls: &Calls, hits: &[Option<&Feature>]) -> String {
    let header = "contig\tpos\tref\talt\ttype\tn_samples\tn_total\tfraction\tn_kmers\tgene\tfeature_type\tproduct\n";
    let mut out = String::from(header);
    let n_total = calls.n_samples;
    for (i, called) in calls.events.iter().enumerate() {
        let contig = contig_name(reference, called.event.contig);
        let pos = u64::from(called.event.pos) + 1;
        let ref_bases = String::from_utf8_lossy(&called.event.reference);
        let alt_bases = String::from_utf8_lossy(&called.event.alt);
        let kind = event_type(called.kind);
        let n_samples = called.samples.len();
        let fraction = if n_total == 0 {
            0.0
        } else {
            n_samples as f64 / f64::from(n_total)
        };
        let n_kmers = called.n_kmers;
        let (gene, feature_type, product) = match hits.get(i).copied().flatten() {
            Some(f) => (f.gene.as_str(), f.kind.as_str(), f.product.as_str()),
            None => ("", "", ""),
        };
        let _ = writeln!(
            out,
            "{contig}\t{pos}\t{ref_bases}\t{alt_bases}\t{kind}\t{n_samples}\t{n_total}\t{fraction:.6}\t{n_kmers}\t{gene}\t{feature_type}\t{product}"
        );
    }
    out
}

/// Renders `calls` against `reference` as `per_sample.tsv`, including the `support` column.
pub fn per_sample(reference: &Reference, calls: &Calls) -> String {
    let mut out = String::from("sample\tcontig\tpos\tref\talt\ttype\tsupport\n");
    let mut rows: Vec<(u32, &Event, EventKind, &str)> = Vec::new();
    for called in &calls.events {
        for &sample_idx in &called.samples {
            let support = if called.aligned.binary_search(&sample_idx).is_ok() {
                "alignment"
            } else {
                "kmer"
            };
            rows.push((sample_idx, &called.event, called.kind, support));
        }
    }
    for uncov in &calls.uncovered {
        for &sample_idx in &uncov.samples {
            rows.push((sample_idx, &uncov.event, uncov.kind, "none"));
        }
    }
    rows.sort_unstable_by_key(|&(sample_idx, event, _, _)| (sample_idx, event));
    for (sample_idx, event, kind, support) in rows {
        let sample = sample_name(calls, sample_idx);
        let contig = contig_name(reference, event.contig);
        let pos = u64::from(event.pos) + 1;
        let ref_bases = String::from_utf8_lossy(&event.reference);
        let alt_bases = String::from_utf8_lossy(&event.alt);
        let kind = event_type(kind);
        let _ = writeln!(
            out,
            "{sample}\t{contig}\t{pos}\t{ref_bases}\t{alt_bases}\t{kind}\t{support}"
        );
    }
    out
}

/// Renders `calls` against `reference` as `structural_signals.tsv`.
pub fn signals(reference: &Reference, calls: &Calls) -> String {
    let mut out = String::from("sample\ttype\tcontig1\tpos1\tcontig2\tpos2\tlength\tstatus\n");
    for sig in &calls.signals {
        let sample = sample_name(calls, sig.sample);
        match (sig.status, sig.signal) {
            (SignalStatus::Placed, Some(s)) => {
                let kind = signal_type(s.kind);
                let c1 = contig_name(reference, s.left_contig);
                let p1 = u64::from(s.left_pos) + 1;
                let c2 = contig_name(reference, s.right_contig);
                let p2 = u64::from(s.right_pos) + 1;
                let _ = writeln!(
                    out,
                    "{sample}\t{kind}\t{c1}\t{p1}\t{c2}\t{p2}\t{}\tplaced",
                    s.length
                );
            }
            _ => {
                let _ = writeln!(out, "{sample}\t.\t.\t.\t.\t.\t.\tunplaced");
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::annotate::{annotate, Annotation};
    use crate::call::{CallStats, CalledEvent, SampleSignal, Signal, SignalKind, UncoveredEvent};
    use crate::testutil::{data, fixture_calls};

    fn body_lines(table: &str) -> Vec<&str> {
        table.lines().skip(1).collect()
    }

    fn sample_reference() -> Reference {
        Reference::from_records(vec![
            ("chr1".into(), b"ACGTACGTAC".to_vec()),
            ("chr2".into(), b"GGGG".to_vec()),
        ])
    }

    fn sample_calls() -> Calls {
        Calls {
            events: vec![
                CalledEvent {
                    event: Event {
                        contig: 0,
                        pos: 2,
                        reference: b"G".to_vec(),
                        alt: b"T".to_vec(),
                    },
                    kind: EventKind::Snp,
                    samples: vec![0, 1],
                    aligned: vec![1],
                    n_kmers: 4,
                },
                CalledEvent {
                    event: Event {
                        contig: 1,
                        pos: 0,
                        reference: b"GG".to_vec(),
                        alt: b"G".to_vec(),
                    },
                    kind: EventKind::Del,
                    samples: vec![1],
                    aligned: Vec::new(),
                    n_kmers: 2,
                },
            ],
            uncovered: vec![UncoveredEvent {
                event: Event {
                    contig: 0,
                    pos: 5,
                    reference: b"C".to_vec(),
                    alt: b"A".to_vec(),
                },
                kind: EventKind::Snp,
                samples: vec![0],
            }],
            signals: vec![
                SampleSignal {
                    sample: 0,
                    sample_contig: 0,
                    run_start: 0,
                    status: SignalStatus::Placed,
                    signal: Some(Signal {
                        kind: SignalKind::Inv,
                        left_contig: 0,
                        left_pos: 1,
                        left_reverse: false,
                        right_contig: 0,
                        right_pos: 5,
                        right_reverse: true,
                        length: 0,
                    }),
                },
                SampleSignal {
                    sample: 1,
                    sample_contig: 0,
                    run_start: 0,
                    status: SignalStatus::Unplaced,
                    signal: None,
                },
            ],
            sample_names: vec!["a".to_string(), "b".to_string()],
            n_samples: 2,
            stats: CallStats::default(),
        }
    }

    #[test]
    fn mutations_tsv_format() {
        let got = mutations(&sample_reference(), &sample_calls(), &[]);
        let expected = "\
contig\tpos\tref\talt\ttype\tn_samples\tn_total\tfraction\tn_kmers\tgene\tfeature_type\tproduct
chr1\t3\tG\tT\tSNP\t2\t2\t1.000000\t4\t\t\t
chr2\t1\tGG\tG\tDEL\t1\t2\t0.500000\t2\t\t\t
";
        assert_eq!(got, expected);
    }

    #[test]
    fn per_sample_tsv_format() {
        let got = per_sample(&sample_reference(), &sample_calls());
        let expected = "\
sample\tcontig\tpos\tref\talt\ttype\tsupport
a\tchr1\t3\tG\tT\tSNP\tkmer
a\tchr1\t6\tC\tA\tSNP\tnone
b\tchr1\t3\tG\tT\tSNP\talignment
b\tchr2\t1\tGG\tG\tDEL\tkmer
";
        assert_eq!(got, expected);
    }

    #[test]
    fn signals_tsv_format() {
        let got = signals(&sample_reference(), &sample_calls());
        let expected = "\
sample\ttype\tcontig1\tpos1\tcontig2\tpos2\tlength\tstatus
a\tINV\tchr1\t2\tchr1\t6\t0\tplaced
b\t.\t.\t.\t.\t.\t.\tunplaced
";
        assert_eq!(got, expected);
    }

    #[test]
    fn headers() {
        let reference = Reference::from_records(Vec::new());
        let calls = Calls {
            events: Vec::new(),
            uncovered: Vec::new(),
            signals: Vec::new(),
            sample_names: Vec::new(),
            n_samples: 0,
            stats: CallStats::default(),
        };
        assert_eq!(
            mutations(&reference, &calls, &[]),
            "contig\tpos\tref\talt\ttype\tn_samples\tn_total\tfraction\tn_kmers\tgene\tfeature_type\tproduct\n"
        );
        assert_eq!(
            per_sample(&reference, &calls),
            "sample\tcontig\tpos\tref\talt\ttype\tsupport\n"
        );
        assert_eq!(
            signals(&reference, &calls),
            "sample\ttype\tcontig1\tpos1\tcontig2\tpos2\tlength\tstatus\n"
        );
    }

    #[test]
    fn syn_snp_tables() {
        let (reference, calls) = fixture_calls("syn_snp");
        assert_eq!(
            body_lines(&mutations(&reference, &calls, &[])),
            [
                "syn_ref\t3050\tA\tC\tSNP\t20\t20\t1.000000\t15\t\t\t",
                "syn_ref\t3100\tC\tG\tSNP\t18\t20\t0.900000\t15\t\t\t",
            ]
        );
        let per = per_sample(&reference, &calls);
        let per_body = body_lines(&per);
        assert_eq!(per_body.len(), 38);
        assert_eq!(per_body[0], "s01\tsyn_ref\t3050\tA\tC\tSNP\tkmer");
        assert!(body_lines(&signals(&reference, &calls)).is_empty());
    }

    #[test]
    fn syn_snp_annotated() {
        let (reference, calls) = fixture_calls("syn_snp");
        let ann = Annotation::load(&data("syn_snp/annotation.gff3")).unwrap();
        let hits = annotate(&ann, &reference, &calls);
        assert_eq!(
            body_lines(&mutations(&reference, &calls, &hits)),
            [
                "syn_ref\t3050\tA\tC\tSNP\t20\t20\t1.000000\t15\tgeneA\tgene\t",
                "syn_ref\t3100\tC\tG\tSNP\t18\t20\t0.900000\t15\tcdsB\tCDS\tprotein B",
            ]
        );
    }
}
