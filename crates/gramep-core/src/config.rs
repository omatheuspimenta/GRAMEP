//! Run configuration and presets.

use serde::{Deserialize, Serialize};

/// Built-in run presets.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum Preset {
    /// One multi-record file; each record is a sample.
    Virus,
    /// A directory or a sample sheet; each file is a sample.
    Assembly,
}

/// k-mer size: a fixed value or chosen automatically.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum KChoice {
    /// Fixed k-mer size.
    Fixed(u8),
    /// Choose k-mer size automatically.
    Auto,
}

/// Strand treatment for k-mers.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum Strand {
    /// A k-mer and its reverse complement are different k-mers.
    Stranded,
    /// A k-mer and its reverse complement are the same k-mer.
    Canonical,
}

/// How k-mer frequencies are counted across samples.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum Frequency {
    /// Number of samples containing the k-mer.
    Prevalence,
    /// Number of occurrences over all samples.
    Total,
}

/// How the count threshold is chosen.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum Cut {
    /// Single maximum-entropy cut (GRAMEP 1.x).
    #[default]
    Classical,
    /// Multilevel maximum-entropy refinement (`multilevel::multilevel_threshold`).
    Multilevel,
}

/// How ambiguous bases are handled.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum Ambiguous {
    /// Windows with an ambiguous base yield no k-mer.
    SkipKmer,
    /// A record with any ambiguous base contributes nothing.
    DropSequence,
}

/// How input records map to samples.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum Layout {
    /// Each record in an input file is a sample.
    RecordsAreSamples,
    /// Each input file is a sample.
    FilesAreSamples,
}

/// Statistical model used for hotspot testing.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum HotspotModel {
    /// Run both Poisson and negative-binomial tests.
    #[default]
    Both,
    /// Run only the Poisson test.
    Poisson,
}

impl HotspotModel {
    /// Returns `true` when both Poisson and negative-binomial tests are enabled.
    pub fn is_both(&self) -> bool {
        matches!(self, Self::Both)
    }
}

/// Parameters of one run.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Config {
    /// k-mer size selection.
    pub k: KChoice,
    /// Step between consecutive k-mers.
    pub step: usize,
    /// Strand treatment for k-mers.
    pub strand: Strand,
    /// Frequency counting mode.
    pub frequency: Frequency,
    /// Threshold method; missing in older configurations means `Classical`.
    #[serde(default)]
    pub cut: Cut,
    /// Ambiguous-base handling policy.
    pub ambiguous: Ambiguous,
    /// Mapping from input records to samples.
    pub layout: Layout,
    /// Worker threads; `None` uses every available core.
    pub threads: Option<usize>,
    /// Memory budget in bytes; `None` chooses automatically.
    pub memory_bytes: Option<u64>,
    /// Random seed for deterministic operations.
    pub seed: u64,
    /// Density window in bases; `None` picks `density::default_window`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub window: Option<usize>,
    /// Hotspot tests.
    #[serde(default, skip_serializing_if = "HotspotModel::is_both")]
    pub hotspot_model: HotspotModel,
}

impl Config {
    /// Defaults of a preset (`k = 15` for `Virus`, `auto` for `Assembly`).
    pub fn for_preset(preset: Preset) -> Self {
        let (strand, layout, k) = match preset {
            Preset::Virus => (
                Strand::Stranded,
                Layout::RecordsAreSamples,
                KChoice::Fixed(15),
            ),
            Preset::Assembly => (Strand::Canonical, Layout::FilesAreSamples, KChoice::Auto),
        };
        Self {
            k,
            step: 1,
            strand,
            frequency: Frequency::Prevalence,
            cut: Cut::Multilevel,
            ambiguous: Ambiguous::SkipKmer,
            layout,
            threads: None,
            memory_bytes: None,
            seed: 0,
            window: None,
            hotspot_model: HotspotModel::Both,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn virus_preset() {
        let cfg = Config::for_preset(Preset::Virus);
        assert_eq!(cfg.strand, Strand::Stranded);
        assert_eq!(cfg.layout, Layout::RecordsAreSamples);
        assert_eq!(cfg.k, KChoice::Fixed(15));
    }

    #[test]
    fn assembly_preset() {
        let cfg = Config::for_preset(Preset::Assembly);
        assert_eq!(cfg.strand, Strand::Canonical);
        assert_eq!(cfg.layout, Layout::FilesAreSamples);
        assert_eq!(cfg.k, KChoice::Auto);
    }

    #[test]
    fn shared_defaults() {
        for preset in [Preset::Virus, Preset::Assembly] {
            let cfg = Config::for_preset(preset);
            assert_eq!(cfg.frequency, Frequency::Prevalence);
            assert_eq!(cfg.cut, Cut::Multilevel);
            assert_eq!(cfg.ambiguous, Ambiguous::SkipKmer);
            assert_eq!(cfg.step, 1);
        }
    }

    #[test]
    fn json_round_trip() {
        let custom = Config {
            k: KChoice::Fixed(15),
            step: 1,
            strand: Strand::Canonical,
            frequency: Frequency::Total,
            cut: Cut::Classical,
            ambiguous: Ambiguous::DropSequence,
            layout: Layout::FilesAreSamples,
            threads: Some(4),
            memory_bytes: Some(1 << 30),
            seed: 7,
            window: Some(500),
            hotspot_model: HotspotModel::Poisson,
        };
        let cases = [
            Config::for_preset(Preset::Virus),
            Config::for_preset(Preset::Assembly),
            custom,
        ];
        for c in cases {
            let json = serde_json::to_string(&c).unwrap();
            let decoded: Config = serde_json::from_str(&json).unwrap();
            assert_eq!(decoded, c);
        }
    }

    #[test]
    fn json_shape() {
        let actual = serde_json::to_value(Config::for_preset(Preset::Virus)).unwrap();
        let expected = serde_json::json!({
            "k": {"fixed": 15},
            "step": 1,
            "strand": "stranded",
            "frequency": "prevalence",
            "cut": "multilevel",
            "ambiguous": "skip-kmer",
            "layout": "records-are-samples",
            "threads": null,
            "memory_bytes": null,
            "seed": 0
        });
        assert_eq!(actual, expected);
        assert_eq!(
            serde_json::to_value(KChoice::Fixed(15)).unwrap(),
            serde_json::json!({"fixed": 15})
        );
    }

    #[test]
    fn missing_cut_is_classical() {
        let mut json = serde_json::to_value(Config::for_preset(Preset::Virus)).unwrap();
        json.as_object_mut().unwrap().remove("cut");
        let decoded: Config = serde_json::from_value(json).unwrap();
        assert_eq!(decoded.cut, Cut::Classical);
    }

    #[test]
    fn unknown_value_rejected() {
        assert!(serde_json::from_str::<Strand>("\"both\"").is_err());
        assert!(serde_json::from_str::<Cut>("\"otsu\"").is_err());
    }
}
