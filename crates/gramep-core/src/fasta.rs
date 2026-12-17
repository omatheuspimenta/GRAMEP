//! Streaming FASTA reader (plain or gzip, detected from the content).

use std::fs::File;
use std::path::Path;

use needletail::errors::{ParseError, ParseErrorKind};

use crate::error::GramepError;

/// Calls `f(id, seq)` once per record of the FASTA file at `path`, in file order, and
/// returns the number of records.
///
/// `id` is the header up to the first space or tab (invalid UTF-8 is replaced
/// lossily); `seq` holds the sequence bytes with line breaks removed. Plain and gzip
/// input are both accepted; the format is detected from the content. An error
/// returned by `f` stops the reading and is returned unchanged.
pub fn for_each_record<P, F>(path: P, mut f: F) -> Result<u64, GramepError>
where
    P: AsRef<Path>,
    F: FnMut(&str, &[u8]) -> Result<(), GramepError>,
{
    let path = path.as_ref();
    let file = File::open(path).map_err(|source| GramepError::Io {
        path: path.to_path_buf(),
        source,
    })?;
    let mut reader = needletail::parse_fastx_reader(file).map_err(|e| map_parse_error(path, e))?;
    let mut count: u64 = 0;
    while let Some(record) = reader.next() {
        let record = record.map_err(|e| map_parse_error(path, e))?;
        let raw_id = record.id();
        let end = raw_id
            .iter()
            .position(|&b| b == b' ' || b == b'\t')
            .unwrap_or(raw_id.len());
        let id = String::from_utf8_lossy(&raw_id[..end]);
        f(&id, &record.seq())?;
        count += 1;
    }
    Ok(count)
}

fn map_parse_error(path: &Path, err: ParseError) -> GramepError {
    match err.kind {
        ParseErrorKind::EmptyFile => GramepError::EmptyInput {
            path: path.to_path_buf(),
        },
        ParseErrorKind::Io => GramepError::Io {
            path: path.to_path_buf(),
            source: std::io::Error::other(err.to_string()),
        },
        _ => GramepError::NotFasta {
            path: path.to_path_buf(),
            detail: err.to_string(),
        },
    }
}

#[cfg(test)]
mod tests {
    use std::path::PathBuf;

    use super::*;

    fn data(rel: &str) -> PathBuf {
        PathBuf::from(concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data")).join(rel)
    }

    fn read_all(path: &Path) -> Result<Vec<(String, Vec<u8>)>, GramepError> {
        let mut out = Vec::new();
        for_each_record(path, |id, seq| {
            out.push((id.to_string(), seq.to_vec()));
            Ok(())
        })?;
        Ok(out)
    }

    fn temp_file(name: &str, content: &[u8]) -> PathBuf {
        let path = std::env::temp_dir().join(format!("gramep-fasta-{}-{name}", std::process::id()));
        std::fs::write(&path, content).unwrap();
        path
    }

    #[test]
    fn reads_plain_fasta() {
        let path = data("syn_snp/variant.fasta");
        let records = read_all(&path).unwrap();
        assert_eq!(records.len(), 20);
        for (i, (id, _)) in records.iter().enumerate() {
            assert_eq!(id, &format!("s{:02}", i + 1));
        }
        let count = for_each_record(&path, |_, _| Ok(())).unwrap();
        assert_eq!(count, 20);
    }

    #[test]
    fn reads_gzip_same_as_plain() {
        let gz = read_all(&data("syn_edge/variant.fasta.gz")).unwrap();
        let plain = read_all(&data("syn_snp/variant.fasta")).unwrap();
        assert_eq!(gz, plain);
    }

    #[test]
    fn empty_file_is_empty_input() {
        let res = for_each_record(data("syn_edge/empty.fasta"), |_, _| Ok(()));
        assert!(matches!(res, Err(GramepError::EmptyInput { .. })));
    }

    #[test]
    fn text_file_is_not_fasta() {
        let res = for_each_record(data("syn_edge/not_fasta.txt"), |_, _| Ok(()));
        assert!(matches!(res, Err(GramepError::NotFasta { .. })));
    }

    #[test]
    fn missing_file_is_io_with_path() {
        let expected = data("syn_edge/does_not_exist.fasta");
        let err = for_each_record(&expected, |_, _| Ok(())).unwrap_err();
        let msg = err.to_string();
        assert!(msg.contains("does_not_exist.fasta"));
        assert!(matches!(err, GramepError::Io { path, .. } if path == expected));
    }

    #[test]
    fn multi_contig_reference() {
        let records = read_all(&data("syn_multi/reference.fasta")).unwrap();
        let ids: Vec<&str> = records.iter().map(|(id, _)| id.as_str()).collect();
        let lens: Vec<usize> = records.iter().map(|(_, seq)| seq.len()).collect();
        assert_eq!(ids, vec!["chrA", "chrB", "chrC"]);
        assert_eq!(lens, vec![1200, 1000, 1000]);
    }

    #[test]
    fn wrapped_lines_joined() {
        let records = read_all(&data("syn_multi/reference.fasta")).unwrap();
        for (_, seq) in &records {
            assert!(!seq.contains(&b'\n'));
            assert!(!seq.contains(&b'\r'));
        }
        let p = temp_file("wrapped.fasta", b">x\r\nACGT\r\nAC\r\n");
        let tmp_records = read_all(&p).unwrap();
        let _ = std::fs::remove_file(&p);
        assert_eq!(tmp_records, vec![("x".to_string(), b"ACGTAC".to_vec())]);
    }

    #[test]
    fn id_stops_at_whitespace() {
        let p = temp_file("ws.fasta", b">id1 some description\nACGT\n>id2\tmore\nTT\n");
        let records = read_all(&p).unwrap();
        let _ = std::fs::remove_file(&p);
        let ids: Vec<&str> = records.iter().map(|(id, _)| id.as_str()).collect();
        assert_eq!(ids, vec!["id1", "id2"]);
    }

    #[test]
    fn callback_error_stops_reading() {
        let mut calls = 0usize;
        let res = for_each_record(data("syn_snp/variant.fasta"), |_, _| {
            calls += 1;
            if calls == 3 {
                return Err(GramepError::Internal("stop".into()));
            }
            Ok(())
        });
        assert_eq!(calls, 3);
        assert!(matches!(res, Err(GramepError::Internal(m)) if m == "stop"));
    }
}
