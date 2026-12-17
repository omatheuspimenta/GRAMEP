//! Error type shared by every gramep-core module.

use std::path::PathBuf;

/// Every error that gramep-core can return.
#[derive(Debug, thiserror::Error)]
pub enum GramepError {
    /// Reading or opening a file failed.
    #[error("cannot read {}: {source}", path.display())]
    Io {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },
    /// Input file contains no data.
    #[error("input file {} is empty", path.display())]
    EmptyInput { path: PathBuf },
    /// Input file is not a valid FASTA file.
    #[error("{} is not a FASTA file: {detail}", path.display())]
    NotFasta { path: PathBuf, detail: String },
    /// A sample directory or sample sheet is not usable.
    #[error("{}: {detail}", path.display())]
    InvalidSamples { path: PathBuf, detail: String },
    /// Requested k-mer size is outside the supported range.
    #[error("invalid k-mer size {k}: k must be between 3 and 64")]
    InvalidK { k: usize },
    /// Sequence is shorter than the requested k-mer size.
    #[error("sequence {id} has length {len}, shorter than k = {k}")]
    SequenceTooShort { id: String, len: usize, k: usize },
    /// No samples were found in the input.
    #[error("no samples were found in the input")]
    NoSamples,
    /// A class has fewer samples than required.
    #[error("class {class} has too few samples ({n})")]
    TooFewSamples { class: String, n: usize },
    /// Requested step size is not supported by get-mutations.
    #[error("step {step} is not supported by get-mutations; use --step 1")]
    StepUnsupported { step: usize },
    /// An annotation file is not valid GFF3.
    #[error("{} line {line}: {detail}", path.display())]
    InvalidAnnotation {
        path: PathBuf,
        line: usize,
        detail: String,
    },
    /// Unexpected internal error.
    #[error("internal error: {0}")]
    Internal(String),
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn io_message_has_path() {
        let err = GramepError::Io {
            path: "data/missing.fasta".into(),
            source: std::io::Error::new(std::io::ErrorKind::NotFound, "no such file"),
        };
        let msg = err.to_string();
        assert!(msg.contains("data/missing.fasta"));
        assert!(msg.contains("no such file"));
        assert!(std::error::Error::source(&err).is_some());
    }

    #[test]
    fn empty_input_message_has_path() {
        let err = GramepError::EmptyInput {
            path: "x/empty.fasta".into(),
        };
        assert!(err.to_string().contains("x/empty.fasta"));
    }

    #[test]
    fn not_fasta_message_has_path_and_detail() {
        let err = GramepError::NotFasta {
            path: "x/not_fasta.txt".into(),
            detail: "first byte is 'h'".into(),
        };
        let msg = err.to_string();
        assert!(msg.contains("x/not_fasta.txt"));
        assert!(msg.contains("first byte is 'h'"));
    }

    #[test]
    fn invalid_samples_message_has_path_and_detail() {
        let err = GramepError::InvalidSamples {
            path: "sheet.tsv".into(),
            detail: "missing column 'path'".into(),
        };
        assert_eq!(err.to_string(), "sheet.tsv: missing column 'path'");
    }

    #[test]
    fn invalid_k_message_has_k() {
        let err = GramepError::InvalidK { k: 65 };
        assert!(err.to_string().contains("65"));
    }

    #[test]
    fn sequence_too_short_has_id_len_and_k() {
        let err = GramepError::SequenceTooShort {
            id: "short".into(),
            len: 10,
            k: 15,
        };
        let msg = err.to_string();
        assert!(msg.contains("short"));
        assert!(msg.contains("10"));
        assert!(msg.contains("15"));
    }

    #[test]
    fn no_samples_message() {
        let err = GramepError::NoSamples;
        assert!(err.to_string().contains("no samples"));
    }

    #[test]
    fn too_few_samples_has_class_and_n() {
        let err = GramepError::TooFewSamples {
            class: "Alpha".into(),
            n: 1,
        };
        let msg = err.to_string();
        assert!(msg.contains("Alpha"));
        assert!(msg.contains("(1)"));
    }

    #[test]
    fn step_unsupported_has_step() {
        let err = GramepError::StepUnsupported { step: 2 };
        assert!(err.to_string().contains("step 2"));
    }

    #[test]
    fn internal_has_message() {
        let err = GramepError::Internal("bad state".into());
        assert!(err.to_string().contains("bad state"));
    }
}
