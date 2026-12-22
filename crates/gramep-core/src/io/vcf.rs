//! Pure VCF 4.3 (sites-only) writer.

use std::fmt::Write as _;

use crate::call::Calls;
use crate::refindex::Reference;

const INFO_HEADER: &str = "\
##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Number of samples carrying the alternative allele\">\n\
##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Number of samples in the class\">\n\
##INFO=<ID=AF,Number=A,Type=Float,Description=\"Fraction of samples carrying the alternative allele\">\n\
##INFO=<ID=NK,Number=1,Type=Integer,Description=\"Distinct exclusive k-mers supporting the event\">\n\
##INFO=<ID=TYPE,Number=A,Type=String,Description=\"Event type: SNP, INS or DEL\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";

/// Renders `calls` against `reference` as a sites-only VCF 4.3 document.
pub fn render(reference: &Reference, calls: &Calls) -> String {
    let mut out = String::new();
    let _ = writeln!(out, "##fileformat=VCFv4.3");
    let _ = writeln!(out, "##source=GRAMEP {}", crate::VERSION);
    for contig in reference.contigs() {
        let len = contig.seq.len();
        let _ = writeln!(out, "##contig=<ID={},length={len}>", contig.name);
    }
    out.push_str(INFO_HEADER);

    let an = calls.n_samples;
    for called in &calls.events {
        let Some(contig) = reference.contigs().get(called.event.contig as usize) else {
            continue;
        };
        let pos = u64::from(called.event.pos) + 1;
        let ref_bases = String::from_utf8_lossy(&called.event.reference);
        let alt_bases = String::from_utf8_lossy(&called.event.alt);
        let ac = called.samples.len();
        let af = if an == 0 {
            0.0
        } else {
            ac as f64 / f64::from(an)
        };
        let nk = called.n_kmers;
        let kind = super::event_type(called.kind);
        let _ = writeln!(
            out,
            "{}\t{pos}\t.\t{ref_bases}\t{alt_bases}\t.\t.\tAC={ac};AN={an};AF={af:.6};NK={nk};TYPE={kind}",
            contig.name
        );
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::call::{CallStats, CalledEvent, Event, EventKind};
    use crate::testutil::fixture_calls;

    fn body_lines(vcf: &str) -> Vec<&str> {
        vcf.lines()
            .skip_while(|line| !line.starts_with("#CHROM"))
            .skip(1)
            .collect()
    }

    fn hand_built() -> (Reference, Calls) {
        let reference = Reference::from_records(vec![
            ("chrA".into(), b"ACGTACGTAC".to_vec()),
            ("chrB".into(), b"GGGGCCCC".to_vec()),
        ]);
        let calls = Calls {
            events: vec![
                CalledEvent {
                    event: Event {
                        contig: 0,
                        pos: 2,
                        reference: b"G".to_vec(),
                        alt: b"T".to_vec(),
                    },
                    kind: EventKind::Snp,
                    samples: vec![0, 1, 2],
                    aligned: Vec::new(),
                    n_kmers: 5,
                },
                CalledEvent {
                    event: Event {
                        contig: 1,
                        pos: 0,
                        reference: b"GG".to_vec(),
                        alt: b"G".to_vec(),
                    },
                    kind: EventKind::Del,
                    samples: vec![3],
                    aligned: Vec::new(),
                    n_kmers: 2,
                },
            ],
            uncovered: Vec::new(),
            signals: Vec::new(),
            sample_names: vec!["s1".into(), "s2".into(), "s3".into(), "s4".into()],
            n_samples: 4,
            stats: CallStats::default(),
        };
        (reference, calls)
    }

    #[test]
    fn header_lines() {
        let (reference, calls) = fixture_calls("syn_snp");
        let vcf = render(&reference, &calls);
        let lines: Vec<&str> = vcf.lines().collect();
        assert_eq!(lines[0], "##fileformat=VCFv4.3");
        assert_eq!(lines[1], format!("##source=GRAMEP {}", crate::VERSION));
        let contig_lines: Vec<&&str> = lines
            .iter()
            .filter(|line| line.starts_with("##contig="))
            .collect();
        assert_eq!(contig_lines, [&"##contig=<ID=syn_ref,length=3200>"]);
        assert_eq!(lines[2], "##contig=<ID=syn_ref,length=3200>");
        let info_ids: Vec<&str> = lines[3..8]
            .iter()
            .map(|line| {
                let rest = line.strip_prefix("##INFO=<ID=").unwrap();
                rest.split(',').next().unwrap()
            })
            .collect();
        assert_eq!(info_ids, ["AC", "AN", "AF", "NK", "TYPE"]);
        assert_eq!(lines[8], "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO");
    }

    #[test]
    fn syn_snp_body() {
        let (reference, calls) = fixture_calls("syn_snp");
        let vcf = render(&reference, &calls);
        assert_eq!(
            body_lines(&vcf),
            [
                "syn_ref\t3050\t.\tA\tC\t.\t.\tAC=20;AN=20;AF=1.000000;NK=15;TYPE=SNP",
                "syn_ref\t3100\t.\tC\tG\t.\t.\tAC=18;AN=20;AF=0.900000;NK=15;TYPE=SNP",
            ]
        );
    }

    #[test]
    fn syn_indel_body() {
        let (reference, calls) = fixture_calls("syn_indel");
        let vcf = render(&reference, &calls);
        assert_eq!(
            body_lines(&vcf),
            [
                "syn_ref\t999\t.\tCACG\tC\t.\t.\tAC=20;AN=20;AF=1.000000;NK=13;TYPE=DEL",
                "syn_ref\t2000\t.\tA\tAACG\t.\t.\tAC=20;AN=20;AF=1.000000;NK=17;TYPE=INS",
            ]
        );
    }

    #[test]
    fn hand_built_order_and_contigs() {
        let (reference, calls) = hand_built();
        let vcf = render(&reference, &calls);
        let contig_lines: Vec<&str> = vcf
            .lines()
            .filter(|line| line.starts_with("##contig="))
            .collect();
        assert_eq!(
            contig_lines,
            [
                "##contig=<ID=chrA,length=10>",
                "##contig=<ID=chrB,length=8>",
            ]
        );
        assert_eq!(
            body_lines(&vcf),
            [
                "chrA\t3\t.\tG\tT\t.\t.\tAC=3;AN=4;AF=0.750000;NK=5;TYPE=SNP",
                "chrB\t1\t.\tGG\tG\t.\t.\tAC=1;AN=4;AF=0.250000;NK=2;TYPE=DEL",
            ]
        );
        assert!(vcf.ends_with('\n'));
    }

    #[test]
    fn unknown_contig_skipped() {
        let (reference, mut calls) = hand_built();
        calls.events.push(CalledEvent {
            event: Event {
                contig: 7,
                pos: 0,
                reference: b"A".to_vec(),
                alt: b"C".to_vec(),
            },
            kind: EventKind::Snp,
            samples: vec![0],
            aligned: Vec::new(),
            n_kmers: 1,
        });
        let vcf = render(&reference, &calls);
        assert_eq!(
            body_lines(&vcf),
            [
                "chrA\t3\t.\tG\tT\t.\t.\tAC=3;AN=4;AF=0.750000;NK=5;TYPE=SNP",
                "chrB\t1\t.\tGG\tG\t.\t.\tAC=1;AN=4;AF=0.250000;NK=2;TYPE=DEL",
            ]
        );
    }

    #[test]
    fn bcftools_accepts() {
        let Ok(ver) = std::process::Command::new("bcftools")
            .arg("--version")
            .output()
        else {
            return;
        };
        if !ver.status.success() {
            return;
        }
        let (reference, calls) = fixture_calls("syn_snp");
        let tmp = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(tmp.path(), render(&reference, &calls)).unwrap();
        let out = std::process::Command::new("bcftools")
            .arg("view")
            .arg(tmp.path())
            .output()
            .unwrap();
        assert!(out.status.success());
    }
}
