//! Helpers for run-manifest metadata: file hashing and UTC timestamps.

use std::fs::File;
use std::io::Read;
use std::path::Path;
use std::time::{SystemTime, UNIX_EPOCH};

use sha2::{Digest, Sha256};

use crate::error::GramepError;

const CHUNK_SIZE: usize = 65_536;

/// Compute the lowercase hex SHA-256 digest of a file, streaming in 64 KiB chunks.
pub fn sha256_file(path: &Path) -> Result<String, GramepError> {
    let mut file = File::open(path).map_err(|source| GramepError::Io {
        path: path.to_path_buf(),
        source,
    })?;
    let mut hasher = Sha256::new();
    let mut buf = [0u8; CHUNK_SIZE];
    loop {
        let n = file.read(&mut buf).map_err(|source| GramepError::Io {
            path: path.to_path_buf(),
            source,
        })?;
        if n == 0 {
            break;
        }
        hasher.update(&buf[..n]);
    }
    Ok(format!("{:x}", hasher.finalize()))
}

/// Format Unix epoch seconds as a UTC ISO-8601 timestamp (`YYYY-MM-DDTHH:MM:SSZ`).
pub fn utc_timestamp(secs: u64) -> String {
    let days = (secs / 86_400) as i64;
    let rem = secs % 86_400;
    let hour = rem / 3_600;
    let minute = (rem % 3_600) / 60;
    let second = rem % 60;

    // Howard Hinnant's civil_from_days algorithm (proleptic Gregorian calendar).
    let z = days + 719_468;
    let era = if z >= 0 { z } else { z - 146_096 } / 146_097;
    let doe = (z - era * 146_097) as u64;
    let yoe = (doe - doe / 1_460 + doe / 36_524 - doe / 146_096) / 365;
    let y = (yoe as i64) + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let year = y + i64::from(m <= 2);

    format!("{year:04}-{m:02}-{d:02}T{hour:02}:{minute:02}:{second:02}Z")
}

/// Read `SOURCE_DATE_EPOCH` from the environment, returning `None` if unset or invalid.
pub fn source_date_epoch() -> Option<u64> {
    parse_epoch(std::env::var("SOURCE_DATE_EPOCH").ok().as_deref())
}

fn parse_epoch(value: Option<&str>) -> Option<u64> {
    let s = value?.trim();
    if s.is_empty() {
        return None;
    }
    s.parse::<u64>().ok()
}

/// Return seconds since the Unix epoch, or `0` if the system clock is before the epoch.
pub fn now_secs() -> u64 {
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0, |d| d.as_secs())
}

#[cfg(test)]
mod tests {
    use std::io::Write;

    use tempfile::{tempdir, NamedTempFile};

    use super::*;

    #[test]
    fn sha256_known_values() {
        let mut abc = NamedTempFile::new().unwrap();
        abc.write_all(b"abc").unwrap();
        assert_eq!(
            sha256_file(abc.path()).unwrap(),
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
        );

        let empty = NamedTempFile::new().unwrap();
        assert_eq!(
            sha256_file(empty.path()).unwrap(),
            "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
        );

        let data = vec![b'A'; 200_000];
        let mut large = NamedTempFile::new().unwrap();
        large.write_all(&data).unwrap();
        let expected = format!("{:x}", Sha256::digest(&data));
        assert_eq!(sha256_file(large.path()).unwrap(), expected);
    }

    #[test]
    fn sha256_missing_file() {
        let dir = tempdir().unwrap();
        let missing = dir.path().join("does_not_exist.bin");
        let err = sha256_file(&missing).unwrap_err();
        assert!(matches!(err, GramepError::Io { .. }));
    }

    #[test]
    fn timestamps() {
        assert_eq!(utc_timestamp(0), "1970-01-01T00:00:00Z");
        assert_eq!(utc_timestamp(1_700_000_000), "2023-11-14T22:13:20Z");
        assert_eq!(utc_timestamp(951_782_400), "2000-02-29T00:00:00Z");
        assert_eq!(utc_timestamp(4_102_444_800), "2100-01-01T00:00:00Z");
    }

    #[test]
    fn source_date_epoch_parsing() {
        assert_eq!(parse_epoch(None), None);
        assert_eq!(parse_epoch(Some("")), None);
        assert_eq!(parse_epoch(Some(" 42 ")), Some(42));
        assert_eq!(parse_epoch(Some("x")), None);
    }
}
