//! Pure BED writer for called events.

use std::fmt::Write as _;

use crate::call::Calls;
use crate::refindex::Reference;

/// Renders `calls` against `reference` as a 4-column BED document.
pub fn mutations(reference: &Reference, calls: &Calls) -> String {
    let mut out = String::new();
    for called in &calls.events {
        let Some(contig) = reference.contigs().get(called.event.contig as usize) else {
            continue;
        };
        let start0 = u64::from(called.event.pos);
        let end0 = start0 + called.event.reference.len() as u64;
        let ref_bases = String::from_utf8_lossy(&called.event.reference);
        let alt_bases = String::from_utf8_lossy(&called.event.alt);
        let _ = writeln!(
            out,
            "{}\t{start0}\t{end0}\t{ref_bases}>{alt_bases}",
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

    #[test]
    fn syn_snp_bed() {
        let (reference, calls) = fixture_calls("syn_snp");
        assert_eq!(
            mutations(&reference, &calls),
            "syn_ref\t3049\t3050\tA>C\nsyn_ref\t3099\t3100\tC>G\n"
        );
    }

    #[test]
    fn syn_indel_bed() {
        let (reference, calls) = fixture_calls("syn_indel");
        assert_eq!(
            mutations(&reference, &calls),
            "syn_ref\t998\t1002\tCACG>C\nsyn_ref\t1999\t2000\tA>AACG\n"
        );
    }

    #[test]
    fn interval_is_ref_span() {
        let reference = Reference::from_records(vec![("chrA".into(), b"ACGTACGTAC".to_vec())]);
        let calls = Calls {
            events: vec![CalledEvent {
                event: Event {
                    contig: 0,
                    pos: 4,
                    reference: b"GTA".to_vec(),
                    alt: b"G".to_vec(),
                },
                kind: EventKind::Del,
                samples: vec![0],
                aligned: Vec::new(),
                n_kmers: 1,
            }],
            uncovered: Vec::new(),
            signals: Vec::new(),
            sample_names: vec!["s1".into()],
            n_samples: 1,
            stats: CallStats::default(),
        };
        assert_eq!(mutations(&reference, &calls), "chrA\t4\t7\tGTA>G\n");
    }
}
