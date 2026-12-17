//! Input resolution: classes, samples and the preset the input implies.

use std::collections::{BTreeMap, HashSet};
use std::ffi::OsString;
use std::path::{Path, PathBuf};

use crate::config::Preset;
use crate::error::GramepError;

const COMPRESSION_SUFFIXES: &[&str] = &[".gz", ".bz2", ".xz", ".zst"];
const SEQUENCE_SUFFIXES: &[&str] = &[".fasta", ".fa", ".fna", ".fas"];

/// How the user gave the input.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Input {
    /// One sequence file; each record is a sample.
    File(PathBuf),
    /// A directory of sequence files; each file is a sample.
    Directory(PathBuf),
    /// A tab-separated sheet with the columns `sample`, `class` and `path`.
    Sheet(PathBuf),
}

/// Where the sequences of a sample come from.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SampleSource {
    /// Every record of this file is a separate sample (named by its record id).
    Records { path: PathBuf },
    /// This whole file is one sample; its records are contigs.
    File { name: String, path: PathBuf },
}

/// A named group of samples.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Class {
    /// Name of the class.
    pub name: String,
    /// Samples belonging to this class.
    pub samples: Vec<SampleSource>,
}

/// The resolved input.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SampleSet {
    /// Preset implied by the input layout.
    pub preset: Preset,
    /// Resolved sample classes.
    pub classes: Vec<Class>,
}

fn strip_suffix_ci<'a>(name: &'a str, suffixes: &[&str]) -> &'a str {
    for suffix in suffixes {
        if name.len() >= suffix.len() {
            let split = name.len() - suffix.len();
            if name.is_char_boundary(split) && name[split..].eq_ignore_ascii_case(suffix) {
                return &name[..split];
            }
        }
    }
    name
}

/// Name of a sample or class from its file path (see the module rule).
pub fn class_name(path: &Path) -> String {
    let file_name = path
        .file_name()
        .map(|n| n.to_string_lossy())
        .unwrap_or_default();
    let without_comp = strip_suffix_ci(&file_name, COMPRESSION_SUFFIXES);
    strip_suffix_ci(without_comp, SEQUENCE_SUFFIXES).to_string()
}

/// Sequence files directly inside `dir`: regular files whose name, case-insensitive, ends
/// with a sequence suffix, optionally followed by `.gz`; sorted by file name.
pub fn discover_sequence_files(dir: &Path) -> Result<Vec<PathBuf>, GramepError> {
    let entries = std::fs::read_dir(dir).map_err(|source| GramepError::Io {
        path: dir.to_path_buf(),
        source,
    })?;
    let mut found: Vec<(OsString, PathBuf)> = Vec::new();
    for entry in entries {
        let entry = entry.map_err(|source| GramepError::Io {
            path: dir.to_path_buf(),
            source,
        })?;
        let path = entry.path();
        if !path.is_file() {
            continue;
        }
        let file_name = entry.file_name();
        let name_str = file_name.to_string_lossy();
        let without_gz = strip_suffix_ci(&name_str, &[".gz"]);
        let without_seq = strip_suffix_ci(without_gz, SEQUENCE_SUFFIXES);
        if without_seq.len() < without_gz.len() {
            found.push((file_name, path));
        }
    }
    found.sort_by(|a, b| a.0.cmp(&b.0));
    Ok(found.into_iter().map(|(_, p)| p).collect())
}

fn ensure_regular_file(path: &Path) -> Result<(), GramepError> {
    let meta = std::fs::metadata(path).map_err(|source| GramepError::Io {
        path: path.to_path_buf(),
        source,
    })?;
    if !meta.is_file() {
        return Err(GramepError::Io {
            path: path.to_path_buf(),
            source: std::io::Error::new(std::io::ErrorKind::NotFound, "file not found"),
        });
    }
    Ok(())
}

fn dir_class_name(dir: &Path) -> Result<String, GramepError> {
    if let Some(name) = dir.file_name() {
        return Ok(name.to_string_lossy().into_owned());
    }
    let canon = std::fs::canonicalize(dir).map_err(|source| GramepError::Io {
        path: dir.to_path_buf(),
        source,
    })?;
    Ok(canon
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default())
}

fn resolve_directory(dir: &Path) -> Result<SampleSet, GramepError> {
    let files = discover_sequence_files(dir)?;
    if files.is_empty() {
        return Err(GramepError::NoSamples);
    }
    let mut seen = HashSet::with_capacity(files.len());
    let mut samples = Vec::with_capacity(files.len());
    for path in files {
        let name = class_name(&path);
        if !seen.insert(name.clone()) {
            return Err(GramepError::InvalidSamples {
                path: dir.to_path_buf(),
                detail: format!("duplicate sample name '{name}'"),
            });
        }
        samples.push(SampleSource::File { name, path });
    }
    let class = dir_class_name(dir)?;
    if samples.len() < 2 {
        return Err(GramepError::TooFewSamples {
            class,
            n: samples.len(),
        });
    }
    Ok(SampleSet {
        preset: Preset::Assembly,
        classes: vec![Class {
            name: class,
            samples,
        }],
    })
}

fn resolve_sheet(sheet: &Path) -> Result<SampleSet, GramepError> {
    let text = std::fs::read_to_string(sheet).map_err(|source| GramepError::Io {
        path: sheet.to_path_buf(),
        source,
    })?;
    let mut lines = text
        .split('\n')
        .enumerate()
        .map(|(i, raw)| (i + 1, raw.strip_suffix('\r').unwrap_or(raw)))
        .filter(|(_, line)| !line.trim().is_empty());

    let Some((_, header_line)) = lines.next() else {
        return Err(GramepError::NoSamples);
    };
    let header_cols: Vec<&str> = header_line.split('\t').collect();
    let find_col = |col: &str| -> Result<usize, GramepError> {
        header_cols
            .iter()
            .position(|&c| c == col)
            .ok_or_else(|| GramepError::InvalidSamples {
                path: sheet.to_path_buf(),
                detail: format!("missing column '{col}'"),
            })
    };
    let sample_idx = find_col("sample")?;
    let class_idx = find_col("class")?;
    let path_idx = find_col("path")?;
    let expected_cols = header_cols.len();

    let sheet_dir = sheet.parent().unwrap_or_else(|| Path::new("."));
    let mut seen_samples = HashSet::new();
    let mut by_class: BTreeMap<String, Vec<SampleSource>> = BTreeMap::new();

    for (line_no, line) in lines {
        let fields: Vec<&str> = line.split('\t').collect();
        let (Some(&sample), Some(&class), Some(&raw_path)) = (
            fields.get(sample_idx),
            fields.get(class_idx),
            fields.get(path_idx),
        ) else {
            return Err(GramepError::InvalidSamples {
                path: sheet.to_path_buf(),
                detail: format!(
                    "line {line_no} has {} fields, expected {expected_cols}",
                    fields.len()
                ),
            });
        };
        if fields.len() < expected_cols {
            return Err(GramepError::InvalidSamples {
                path: sheet.to_path_buf(),
                detail: format!(
                    "line {line_no} has {} fields, expected {expected_cols}",
                    fields.len()
                ),
            });
        }
        let path = if Path::new(raw_path).is_absolute() {
            PathBuf::from(raw_path)
        } else {
            sheet_dir.join(raw_path)
        };
        ensure_regular_file(&path)?;
        if !seen_samples.insert(sample.to_string()) {
            return Err(GramepError::InvalidSamples {
                path: sheet.to_path_buf(),
                detail: format!("duplicate sample name '{sample}'"),
            });
        }
        by_class
            .entry(class.to_string())
            .or_default()
            .push(SampleSource::File {
                name: sample.to_string(),
                path,
            });
    }

    if by_class.is_empty() {
        return Err(GramepError::NoSamples);
    }

    let mut classes = Vec::with_capacity(by_class.len());
    for (name, samples) in by_class {
        if samples.len() < 2 {
            return Err(GramepError::TooFewSamples {
                class: name,
                n: samples.len(),
            });
        }
        classes.push(Class { name, samples });
    }
    Ok(SampleSet {
        preset: Preset::Assembly,
        classes,
    })
}

/// Resolves the input into classes and the preset it implies.
pub fn resolve(input: &Input) -> Result<SampleSet, GramepError> {
    match input {
        Input::File(path) => {
            ensure_regular_file(path)?;
            Ok(SampleSet {
                preset: Preset::Virus,
                classes: vec![Class {
                    name: class_name(path),
                    samples: vec![SampleSource::Records {
                        path: path.to_path_buf(),
                    }],
                }],
            })
        }
        Input::Directory(dir) => resolve_directory(dir),
        Input::Sheet(sheet) => resolve_sheet(sheet),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn data(rel: &str) -> PathBuf {
        PathBuf::from(concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data")).join(rel)
    }

    fn write(dir: &Path, name: &str, text: &str) -> PathBuf {
        let path = dir.join(name);
        if let Some(parent) = path.parent() {
            std::fs::create_dir_all(parent).unwrap();
        }
        std::fs::write(&path, text).unwrap();
        path
    }

    #[test]
    fn class_name_rule() {
        assert_eq!(class_name(Path::new("B.1.1.7.fasta")), "B.1.1.7");
        assert_eq!(class_name(Path::new("x/B.1.1.7.fa.gz")), "B.1.1.7");
        assert_eq!(class_name(Path::new("sample.FNA")), "sample");
        assert_eq!(class_name(Path::new("noext")), "noext");
    }

    #[test]
    fn single_file_is_virus() {
        let path = data("syn_snp/variant.fasta");
        let set = resolve(&Input::File(path.clone())).unwrap();
        assert_eq!(set.preset, Preset::Virus);
        assert_eq!(set.classes.len(), 1);
        assert_eq!(set.classes[0].name, "variant");
        assert_eq!(set.classes[0].samples, vec![SampleSource::Records { path }]);
    }

    #[test]
    fn directory_is_assembly() {
        let set = resolve(&Input::Directory(data("syn_snp/samples"))).unwrap();
        assert_eq!(set.preset, Preset::Assembly);
        assert_eq!(set.classes.len(), 1);
        assert_eq!(set.classes[0].name, "samples");
        assert_eq!(set.classes[0].samples.len(), 20);
        for (i, sample) in set.classes[0].samples.iter().enumerate() {
            let expected = format!("s{:02}", i + 1);
            match sample {
                SampleSource::File { name, .. } => assert_eq!(name, &expected),
                SampleSource::Records { .. } => panic!("expected File sample"),
            }
        }
    }

    #[test]
    fn discovery_suffixes() {
        let tmp = tempfile::tempdir().unwrap();
        write(tmp.path(), "a.fasta", ">1\nACGT\n");
        write(tmp.path(), "b.FA", ">1\nACGT\n");
        write(tmp.path(), "c.fna.gz", "");
        write(tmp.path(), "d.txt", "ignored");
        write(tmp.path(), "e.fasta.bz2", "");
        std::fs::create_dir(tmp.path().join("f.fasta")).unwrap();

        let files = discover_sequence_files(tmp.path()).unwrap();
        let names: Vec<String> = files
            .iter()
            .map(|p| p.file_name().unwrap().to_string_lossy().into_owned())
            .collect();
        assert_eq!(names, vec!["a.fasta", "b.FA", "c.fna.gz"]);
    }

    #[test]
    fn sheet_two_classes_relative_paths() {
        let tmp = tempfile::tempdir().unwrap();
        let a1 = write(tmp.path(), "seqs/a1.fasta", ">1\nACGT\n");
        let a2 = write(tmp.path(), "seqs/a2.fasta", ">1\nACGT\n");
        let b1 = write(tmp.path(), "seqs/b1.fasta", ">1\nACGT\n");
        let b2 = write(tmp.path(), "seqs/b2.fasta", ">1\nACGT\n");
        let sheet = write(
            tmp.path(),
            "sheet.tsv",
            "sample\tclass\tpath\nb1\tB\tseqs/b1.fasta\na1\tA\tseqs/a1.fasta\na2\tA\tseqs/a2.fasta\nb2\tB\tseqs/b2.fasta\n",
        );

        let set = resolve(&Input::Sheet(sheet)).unwrap();
        assert_eq!(set.preset, Preset::Assembly);
        let class_names: Vec<&str> = set.classes.iter().map(|c| c.name.as_str()).collect();
        assert_eq!(class_names, vec!["A", "B"]);
        assert_eq!(
            set.classes[0].samples,
            vec![
                SampleSource::File {
                    name: "a1".into(),
                    path: a1,
                },
                SampleSource::File {
                    name: "a2".into(),
                    path: a2,
                },
            ]
        );
        assert_eq!(
            set.classes[1].samples,
            vec![
                SampleSource::File {
                    name: "b1".into(),
                    path: b1,
                },
                SampleSource::File {
                    name: "b2".into(),
                    path: b2,
                },
            ]
        );
    }

    #[test]
    fn sheet_missing_column() {
        let tmp = tempfile::tempdir().unwrap();
        let sheet = write(tmp.path(), "sheet.tsv", "sample\tgroup\tpath\n");
        let err = resolve(&Input::Sheet(sheet)).unwrap_err();
        match err {
            GramepError::InvalidSamples { detail, .. } => {
                assert_eq!(detail, "missing column 'class'");
            }
            other => panic!("unexpected error: {other:?}"),
        }
    }

    #[test]
    fn sheet_duplicate_sample() {
        let tmp = tempfile::tempdir().unwrap();
        write(tmp.path(), "a.fasta", ">1\nACGT\n");
        write(tmp.path(), "b.fasta", ">1\nACGT\n");
        let sheet = write(
            tmp.path(),
            "sheet.tsv",
            "sample\tclass\tpath\na1\tA\ta.fasta\na1\tB\tb.fasta\n",
        );
        let err = resolve(&Input::Sheet(sheet)).unwrap_err();
        match err {
            GramepError::InvalidSamples { detail, .. } => {
                assert!(detail.contains("duplicate sample name 'a1'"));
            }
            other => panic!("unexpected error: {other:?}"),
        }
    }

    #[test]
    fn sheet_short_line() {
        let tmp = tempfile::tempdir().unwrap();
        write(tmp.path(), "a.fasta", ">1\nACGT\n");
        let sheet = write(
            tmp.path(),
            "sheet.tsv",
            "sample\tclass\tpath\na1\tA\ta.fasta\na2\tA\n",
        );
        let err = resolve(&Input::Sheet(sheet)).unwrap_err();
        match err {
            GramepError::InvalidSamples { detail, .. } => {
                assert_eq!(detail, "line 3 has 2 fields, expected 3");
            }
            other => panic!("unexpected error: {other:?}"),
        }
    }

    #[test]
    fn class_with_one_sample() {
        let tmp = tempfile::tempdir().unwrap();
        write(tmp.path(), "a1.fasta", ">1\nACGT\n");
        write(tmp.path(), "a2.fasta", ">1\nACGT\n");
        write(tmp.path(), "b1.fasta", ">1\nACGT\n");
        let sheet = write(
            tmp.path(),
            "sheet.tsv",
            "sample\tclass\tpath\na1\tA\ta1.fasta\na2\tA\ta2.fasta\nb1\tB\tb1.fasta\n",
        );
        let err = resolve(&Input::Sheet(sheet)).unwrap_err();
        match err {
            GramepError::TooFewSamples { class, n: 1 } => assert_eq!(class, "B"),
            other => panic!("unexpected error: {other:?}"),
        }
    }

    #[test]
    fn directory_with_one_file() {
        let tmp = tempfile::tempdir().unwrap();
        let one = tmp.path().join("one");
        std::fs::create_dir(&one).unwrap();
        write(&one, "x.fasta", ">1\nACGT\n");
        let err = resolve(&Input::Directory(one)).unwrap_err();
        assert!(matches!(err, GramepError::TooFewSamples { n: 1, .. }));
    }

    #[test]
    fn empty_directory() {
        let tmp = tempfile::tempdir().unwrap();
        write(tmp.path(), "d.txt", "ignored");
        let err = resolve(&Input::Directory(tmp.path().to_path_buf())).unwrap_err();
        assert!(matches!(err, GramepError::NoSamples));
    }

    #[test]
    fn missing_file() {
        let path = data("syn_edge/nope.fasta");
        let err = resolve(&Input::File(path.clone())).unwrap_err();
        match err {
            GramepError::Io { path: actual, .. } => assert_eq!(actual, path),
            other => panic!("unexpected error: {other:?}"),
        }
    }
}
