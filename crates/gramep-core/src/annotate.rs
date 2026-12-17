//! GFF3 annotation parsing and event-to-feature joining.

use std::collections::HashMap;
use std::path::Path;

use crate::call::Calls;
use crate::error::GramepError;
use crate::refindex::Reference;

/// One feature parsed from a GFF3 record.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Feature {
    /// Reference sequence identifier (column 1).
    pub seqid: String,
    /// Feature type as written (column 3).
    pub kind: String,
    /// 1-based inclusive start coordinate (column 4).
    pub start: u64,
    /// 1-based inclusive end coordinate (column 5).
    pub end: u64,
    /// Gene label (`gene`, else `Name`, else `ID`, else empty).
    pub gene: String,
    /// Product description (`product`, else empty).
    pub product: String,
}

/// GFF3 annotation features in file order.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Annotation {
    features: Vec<Feature>,
}

fn invalid_annotation(path: &Path, line: usize, detail: &str) -> GramepError {
    GramepError::InvalidAnnotation {
        path: path.to_path_buf(),
        line,
        detail: detail.to_string(),
    }
}

fn hex_digit(b: u8) -> Option<u8> {
    match b {
        b'0'..=b'9' => Some(b - b'0'),
        b'a'..=b'f' => Some(b - b'a' + 10),
        b'A'..=b'F' => Some(b - b'A' + 10),
        _ => None,
    }
}

fn decode_percent(bytes: &[u8], i: usize) -> Option<u8> {
    if bytes.get(i) != Some(&b'%') {
        return None;
    }
    let h1 = hex_digit(*bytes.get(i + 1)?)?;
    let h2 = hex_digit(*bytes.get(i + 2)?)?;
    Some((h1 << 4) | h2)
}

fn decode_value(raw: &str) -> String {
    let bytes = raw.as_bytes();
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0;
    while let Some(&b) = bytes.get(i) {
        if let Some(decoded) = decode_percent(bytes, i) {
            out.push(decoded);
            i += 3;
        } else {
            out.push(b);
            i += 1;
        }
    }
    let decoded = String::from_utf8_lossy(&out);
    decoded.replace(['\t', '\n', '\r'], " ")
}

fn parse_attributes(raw: &str) -> (String, String) {
    if raw == "." {
        return (String::new(), String::new());
    }
    let mut gene: Option<String> = None;
    let mut name: Option<String> = None;
    let mut id: Option<String> = None;
    let mut product: Option<String> = None;
    for item in raw.split(';') {
        let item = item.trim();
        if item.is_empty() {
            continue;
        }
        let Some((key, val)) = item.split_once('=') else {
            continue;
        };
        match key {
            "gene" if gene.is_none() => gene = Some(decode_value(val)),
            "Name" if name.is_none() => name = Some(decode_value(val)),
            "ID" if id.is_none() => id = Some(decode_value(val)),
            "product" if product.is_none() => product = Some(decode_value(val)),
            _ => {}
        }
    }
    let chosen_gene = gene.or(name).or(id).unwrap_or_default();
    let chosen_product = product.unwrap_or_default();
    (chosen_gene, chosen_product)
}

fn parse_line(line: &str, path: &Path, line_no: usize) -> Result<Feature, GramepError> {
    let mut fields = line.split('\t');
    let col_err = || invalid_annotation(path, line_no, "expected 9 tab-separated columns");
    let seqid = fields.next().ok_or_else(col_err)?;
    let _source = fields.next().ok_or_else(col_err)?;
    let kind = fields.next().ok_or_else(col_err)?;
    let start_raw = fields.next().ok_or_else(col_err)?;
    let end_raw = fields.next().ok_or_else(col_err)?;
    let _score = fields.next().ok_or_else(col_err)?;
    let _strand = fields.next().ok_or_else(col_err)?;
    let _phase = fields.next().ok_or_else(col_err)?;
    let attrs = fields.next().ok_or_else(col_err)?;
    let Ok(start) = start_raw.parse::<u64>() else {
        return Err(invalid_annotation(path, line_no, "invalid start or end"));
    };
    let Ok(end) = end_raw.parse::<u64>() else {
        return Err(invalid_annotation(path, line_no, "invalid start or end"));
    };
    if start == 0 || end < start {
        return Err(invalid_annotation(path, line_no, "invalid start or end"));
    }
    let (gene, product) = parse_attributes(attrs);
    Ok(Feature {
        seqid: seqid.to_string(),
        kind: kind.to_string(),
        start,
        end,
        gene,
        product,
    })
}

impl Annotation {
    /// Builds an annotation directly from pre-parsed features.
    pub fn from_features(features: Vec<Feature>) -> Self {
        Self { features }
    }

    /// Parses a GFF3 document; `path` is used only in error messages.
    pub fn parse(text: &str, path: &Path) -> Result<Self, GramepError> {
        let mut features = Vec::new();
        for (idx, raw_line) in text.lines().enumerate() {
            let line_no = idx + 1;
            let line = raw_line.strip_suffix('\r').unwrap_or(raw_line);
            if line == "##FASTA" {
                break;
            }
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            features.push(parse_line(line, path, line_no)?);
        }
        Ok(Self { features })
    }

    /// Reads and parses a GFF3 file.
    pub fn load(path: &Path) -> Result<Self, GramepError> {
        let text = std::fs::read_to_string(path).map_err(|source| GramepError::Io {
            path: path.to_path_buf(),
            source,
        })?;
        Self::parse(&text, path)
    }

    /// Parsed features in file order.
    pub fn features(&self) -> &[Feature] {
        &self.features
    }
}

fn feature_rank(kind: &str) -> u8 {
    match kind {
        "CDS" => 0,
        "exon" => 1,
        "mRNA" => 2,
        "gene" => 3,
        _ => 4,
    }
}

/// For each event in `calls.events`, returns the most specific overlapping feature.
pub fn annotate<'a>(
    annotation: &'a Annotation,
    reference: &Reference,
    calls: &Calls,
) -> Vec<Option<&'a Feature>> {
    let features = annotation.features();
    let mut out = vec![None; calls.events.len()];
    if features.is_empty() || calls.events.is_empty() {
        return out;
    }

    let mut by_seqid: HashMap<&str, Vec<(u64, usize)>> = HashMap::new();
    for (idx, feat) in features.iter().enumerate() {
        by_seqid
            .entry(feat.seqid.as_str())
            .or_default()
            .push((feat.start, idx));
    }
    for group in by_seqid.values_mut() {
        group.sort_unstable();
    }

    let mut order: Vec<usize> = (0..calls.events.len()).collect();
    order.sort_by_key(|&i| {
        calls
            .events
            .get(i)
            .map_or((u32::MAX, u32::MAX), |c| (c.event.contig, c.event.pos))
    });

    let mut current_contig: Option<u32> = None;
    let mut current_group: &[(u64, usize)] = &[];
    let mut cursor = 0usize;
    let mut active: Vec<usize> = Vec::new();

    for event_idx in order {
        let Some(called) = calls.events.get(event_idx) else {
            continue;
        };
        if current_contig != Some(called.event.contig) {
            current_contig = Some(called.event.contig);
            current_group = reference
                .contigs()
                .get(called.event.contig as usize)
                .and_then(|c| by_seqid.get(c.name.as_str()))
                .map_or(&[], Vec::as_slice);
            cursor = 0;
            active.clear();
        }
        if current_group.is_empty() {
            continue;
        }
        let pos64 = u64::from(called.event.pos);
        let s = pos64 + 1;
        let e = if called.event.reference.is_empty() {
            s
        } else {
            pos64.saturating_add(called.event.reference.len() as u64)
        };
        while let Some(&(start, feat_idx)) = current_group.get(cursor) {
            if start > e {
                break;
            }
            active.push(feat_idx);
            cursor += 1;
        }
        active.retain(|&idx| features.get(idx).is_some_and(|f| f.end >= s));
        let best = active
            .iter()
            .filter_map(|&idx| {
                let feat = features.get(idx)?;
                if feat.start > e || feat.end < s {
                    return None;
                }
                let len = feat.end.saturating_sub(feat.start);
                let key = (feature_rank(&feat.kind), len, idx);
                Some((key, feat))
            })
            .min_by_key(|&(key, _)| key)
            .map(|(_, feat)| feat);
        if let Some(slot) = out.get_mut(event_idx) {
            *slot = best;
        }
    }

    out
}

#[cfg(test)]
mod tests {
    use std::path::PathBuf;

    use super::*;
    use crate::call::{CallStats, CalledEvent, Event, EventKind};
    use crate::testutil::{data, fixture_calls};

    fn calls_with(events: Vec<(u32, u32, &[u8], &[u8])>) -> Calls {
        let called = events
            .into_iter()
            .map(|(contig, pos, reference, alt)| {
                let kind = if reference.len() == alt.len() {
                    EventKind::Snp
                } else if reference.len() > alt.len() {
                    EventKind::Del
                } else {
                    EventKind::Ins
                };
                CalledEvent {
                    event: Event {
                        contig,
                        pos,
                        reference: reference.to_vec(),
                        alt: alt.to_vec(),
                    },
                    kind,
                    samples: vec![0],
                    n_kmers: 1,
                }
            })
            .collect();
        Calls {
            events: called,
            signals: Vec::new(),
            sample_names: vec!["s1".to_string()],
            n_samples: 1,
            stats: CallStats::default(),
        }
    }

    fn feat(kind: &str, start: u64, end: u64, gene: &str) -> Feature {
        Feature {
            seqid: "c1".into(),
            kind: kind.into(),
            start,
            end,
            gene: gene.into(),
            product: String::new(),
        }
    }

    #[test]
    fn syn_snp_hits() {
        let (reference, calls) = fixture_calls("syn_snp");
        let ann = Annotation::load(&data("syn_snp/annotation.gff3")).unwrap();
        let hits = annotate(&ann, &reference, &calls);
        assert_eq!(hits.len(), 2);
        let h0 = hits[0].unwrap();
        assert_eq!(h0.gene, "geneA");
        assert_eq!(h0.kind, "gene");
        assert_eq!(h0.product, "");
        let h1 = hits[1].unwrap();
        assert_eq!(h1.gene, "cdsB");
        assert_eq!(h1.kind, "CDS");
        assert_eq!(h1.product, "protein B");
    }

    #[test]
    fn other_contig_never_matches() {
        let (reference, calls) = fixture_calls("syn_snp");
        let ann = Annotation::from_features(vec![Feature {
            seqid: "chrX".into(),
            kind: "gene".into(),
            start: 1,
            end: 10_000,
            gene: "gX".into(),
            product: String::new(),
        }]);
        let hits = annotate(&ann, &reference, &calls);
        assert!(!hits.is_empty());
        assert!(hits.iter().all(Option::is_none));
    }

    #[test]
    fn precedence_and_ties() {
        let reference = Reference::from_records(vec![("c1".into(), vec![b'A'; 100])]);
        let calls = calls_with(vec![(0, 49, b"A", b"C")]);

        let all = Annotation::from_features(vec![
            feat("region", 1, 100, "r"),
            feat("gene", 40, 60, "g"),
            feat("mRNA", 40, 60, "m"),
            feat("exon", 45, 55, "e"),
            feat("CDS", 30, 70, "c_long"),
            feat("CDS", 45, 55, "c_short"),
        ]);
        assert_eq!(
            annotate(&all, &reference, &calls)[0].unwrap().gene,
            "c_short"
        );

        let no_cds = Annotation::from_features(vec![
            feat("region", 1, 100, "r"),
            feat("gene", 40, 60, "g"),
            feat("mRNA", 40, 60, "m"),
            feat("exon", 45, 55, "e"),
        ]);
        assert_eq!(
            annotate(&no_cds, &reference, &calls)[0].unwrap().kind,
            "exon"
        );

        let other_only = Annotation::from_features(vec![
            feat("region", 1, 100, "r"),
            feat("five_prime_UTR", 40, 60, "utr"),
        ]);
        assert_eq!(
            annotate(&other_only, &reference, &calls)[0].unwrap().kind,
            "five_prime_UTR"
        );

        let tied =
            Annotation::from_features(vec![feat("gene", 40, 60, "g1"), feat("gene", 40, 60, "g2")]);
        assert_eq!(annotate(&tied, &reference, &calls)[0].unwrap().gene, "g1");
    }

    #[test]
    fn deletion_span() {
        let reference = Reference::from_records(vec![("c1".into(), vec![b'A'; 1100])]);
        let calls = calls_with(vec![(0, 998, b"CACG", b"C")]);

        let right_touch = Annotation::from_features(vec![feat("gene", 1002, 1010, "g")]);
        assert!(annotate(&right_touch, &reference, &calls)[0].is_some());

        let right_miss = Annotation::from_features(vec![feat("gene", 1003, 1010, "g")]);
        assert!(annotate(&right_miss, &reference, &calls)[0].is_none());

        let left_touch = Annotation::from_features(vec![feat("gene", 990, 999, "g")]);
        assert!(annotate(&left_touch, &reference, &calls)[0].is_some());
    }

    #[test]
    fn parse_attributes() {
        let gff = "\
c1\tsrc\tCDS\t1\t10\t.\t+\t0\tID=x;Name=y;gene=z;product=a%2Cb%3Bc
c1\tsrc\tgene\t1\t10\t.\t+\t.\tID=x;Name=y
c1\tsrc\tgene\t1\t10\t.\t+\t.\tID=x
c1\tsrc\tgene\t1\t10\t.\t+\t.\t.
c1\tsrc\tgene\t1\t10\t.\t+\t.\tNote=bad%zz;product=bad%zz
c1\tsrc\tgene\t1\t10\t.\t+\t.\tproduct=hello%09world
";
        let ann = Annotation::parse(gff, Path::new("attr.gff3")).unwrap();
        let f = ann.features();
        assert_eq!(f[0].gene, "z");
        assert_eq!(f[0].product, "a,b;c");
        assert_eq!(f[1].gene, "y");
        assert_eq!(f[2].gene, "x");
        assert_eq!(f[3].gene, "");
        assert_eq!(f[4].product, "bad%zz");
        assert_eq!(f[5].product, "hello world");
    }

    #[test]
    fn parse_skips_and_stops() {
        let gff = "\
##gff-version 3

# a comment
c1\tsrc\tgene\t1\t10\t.\t+\t.\tID=g1\r

##FASTA
>c1
ACGTACGT
this is not valid GFF3 at all
";
        let ann = Annotation::parse(gff, Path::new("fast.gff3")).unwrap();
        assert_eq!(ann.features().len(), 1);
        assert_eq!(ann.features()[0].gene, "g1");
    }

    #[test]
    fn parse_errors() {
        let p = Path::new("bad/file.gff3");
        let few = "##gff-version 3\n\nc1\tsrc\tgene\t1\t10\n";
        let err = Annotation::parse(few, p).unwrap_err();
        assert!(matches!(
            err,
            GramepError::InvalidAnnotation { line: 3, .. }
        ));
        assert!(err.to_string().contains("bad/file.gff3"));

        let zero_start = "c1\tsrc\tgene\t0\t10\t.\t+\t.\tID=g1\n";
        let err = Annotation::parse(zero_start, p).unwrap_err();
        assert!(matches!(
            err,
            GramepError::InvalidAnnotation { line: 1, .. }
        ));
        assert!(err.to_string().contains("bad/file.gff3"));

        let inverted = "c1\tsrc\tgene\t10\t5\t.\t+\t.\tID=g1\n";
        let err = Annotation::parse(inverted, p).unwrap_err();
        assert!(matches!(
            err,
            GramepError::InvalidAnnotation { line: 1, .. }
        ));
        assert!(err.to_string().contains("bad/file.gff3"));

        let non_num = "c1\tsrc\tgene\tabc\t5\t.\t+\t.\tID=g1\n";
        let err = Annotation::parse(non_num, p).unwrap_err();
        assert!(matches!(
            err,
            GramepError::InvalidAnnotation { line: 1, .. }
        ));
    }

    #[test]
    fn sars_cov_2_annotation() {
        let path = PathBuf::from(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../data/reference_annotation/GCF_009858895.2_ASM985889v3_genomic.gff"
        ));
        let ann = Annotation::load(&path).unwrap();
        assert_eq!(ann.features().len(), 59);

        let reference = Reference::from_records(vec![("NC_045512.2".into(), vec![b'A'; 29_903])]);
        let calls = calls_with(vec![
            (0, 11_287, b"T", b"C"),
            (0, 23_603, b"C", b"A"),
            (0, 28_279, b"G", b"T"),
            (0, 99, b"A", b"G"),
            (0, 21_764, b"ATACATG", b"A"),
        ]);
        let hits = annotate(&ann, &reference, &calls);
        assert_eq!(hits.len(), 5);

        let h0 = hits[0].unwrap();
        assert_eq!(h0.gene, "ORF1ab");
        assert_eq!(h0.kind, "CDS");
        assert_eq!(h0.product, "ORF1ab polyprotein");

        let h1 = hits[1].unwrap();
        assert_eq!(h1.gene, "S");
        assert_eq!(h1.kind, "CDS");
        assert_eq!(h1.product, "surface glycoprotein");

        let h2 = hits[2].unwrap();
        assert_eq!(h2.gene, "N");
        assert_eq!(h2.kind, "CDS");
        assert_eq!(h2.product, "nucleocapsid phosphoprotein");

        assert_eq!(hits[3].unwrap().kind, "five_prime_UTR");
        assert_eq!(hits[4].unwrap().gene, "S");
    }

    #[test]
    fn sweep_is_fast() {
        let reference = Reference::from_records(vec![("c1".into(), vec![b'A'; 1_000_100])]);
        let features: Vec<Feature> = (0..100_000u64)
            .map(|i| Feature {
                seqid: "c1".into(),
                kind: "gene".into(),
                start: 10 * i + 1,
                end: 10 * i + 50,
                gene: format!("g{i}"),
                product: String::new(),
            })
            .collect();
        let ann = Annotation::from_features(features);
        let ref_b: &[u8] = b"A";
        let alt_b: &[u8] = b"C";
        let events: Vec<(u32, u32, &[u8], &[u8])> =
            (0..10_000u32).map(|j| (0, 100 * j, ref_b, alt_b)).collect();
        let calls = calls_with(events);

        let start = std::time::Instant::now();
        let hits = annotate(&ann, &reference, &calls);
        assert!(start.elapsed().as_secs_f64() < 2.0);
        assert_eq!(hits.len(), 10_000);
        assert!(hits.iter().all(Option::is_some));
    }
}
