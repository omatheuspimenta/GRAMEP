//! Python functions backed by gramep-core.

use std::collections::{BTreeSet, HashSet};
use std::fmt::Write as _;
use std::fs::File;
use std::io::{BufWriter, Write as _};
use std::path::{Path, PathBuf};
use std::time::Instant;

use gramep_core::annotate::{annotate, Annotation};
use gramep_core::autok::auto_k;
use gramep_core::call::{
    call_class_on_demand, call_class_rescued, rescue_class, CallableRule, Sample, SignalStatus,
};
use gramep_core::config::{
    Ambiguous, Config, Frequency, HotspotModel, KChoice, Layout, Preset, Strand,
};
use gramep_core::count::sample_kmers;
use gramep_core::density::{callable_counts, default_window, windows};
use gramep_core::error::GramepError;
use gramep_core::fasta::for_each_record;
use gramep_core::features::CountMatrix;
use gramep_core::hotspot::hotspots;
use gramep_core::io::manifest::{now_secs, sha256_file, source_date_epoch, utc_timestamp};
use gramep_core::kmer::{validate_k, KmerBits, Width};
use gramep_core::partition::PartitionedAccumulator;
use gramep_core::refindex::{RefSet, Reference};
use gramep_core::samples::{class_name, resolve, Class, Input, SampleSource};
use gramep_core::select::Selection;
use gramep_core::stability::{
    low_confidence, render_tsv, stability_rows, StabilityPool, StabilityRule, POOL_SIZE,
    SKETCH_TARGET,
};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::{PyBytes, PyDict};

/// Samples of a class: `(name, contigs)`.
type ClassSamples = Vec<(String, Vec<Vec<u8>>)>;

enum ApiError {
    Core(GramepError),
    Value(String),
}

impl From<GramepError> for ApiError {
    fn from(err: GramepError) -> Self {
        Self::Core(err)
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Command {
    OnlyKmers,
    Mutations,
}

struct KSelection {
    mode: &'static str,
    reason: Option<&'static str>,
    evaluated: Vec<(usize, u64)>,
}

struct Summary {
    threshold: u64,
    n_informative: u64,
    n_exclusive: usize,
    n_samples: u64,
    k: usize,
    k_reason: Option<&'static str>,
    warnings: Vec<String>,
    n_events: usize,
    n_signals: usize,
    n_unplaced: usize,
}

struct Timing {
    started: u64,
    reproducible: bool,
    clock: Instant,
}

struct StabilityMeta {
    pool: usize,
    scale: f64,
}

struct DensityMeta {
    window: usize,
    model: HotspotModel,
    nb_fallback: bool,
    nb_size: Option<f64>,
    nb_rate: Option<f64>,
    n_windows: usize,
    n_masked: usize,
    n_islands: usize,
}

struct RunMeta<'a> {
    k: u8,
    k_selection: &'a KSelection,
    preset: Preset,
    command: Command,
    timing: &'a Timing,
    calls: Option<(usize, usize, usize, u64)>,
    rescue: Option<(usize, u64)>,
    density: Option<DensityMeta>,
    stability: StabilityMeta,
    warnings: Vec<String>,
}

struct RunRequest {
    reference: String,
    kind: String,
    path: String,
    input: Input,
    config: Config,
    outdir: String,
    preset: Option<String>,
    annotation: Option<String>,
    include_ids: Option<BTreeSet<String>>,
    progress: Option<Py<PyAny>>,
}

const PROGRESS_STEP: u64 = 1 << 20;

struct Progress<'a> {
    callback: Option<&'a Py<PyAny>>,
    done: u64,
    reported: u64,
}

impl<'a> Progress<'a> {
    fn new(callback: Option<&'a Py<PyAny>>) -> Self {
        Self {
            callback,
            done: 0,
            reported: 0,
        }
    }

    fn emit(&mut self) -> Result<(), ApiError> {
        let Some(cb) = self.callback else {
            self.reported = self.done;
            return Ok(());
        };
        Python::attach(|py| cb.call1(py, (self.done,)))
            .map_err(|e| ApiError::Value(format!("progress callback failed: {e}")))?;
        self.reported = self.done;
        Ok(())
    }

    fn add(&mut self, bytes: u64) -> Result<(), ApiError> {
        self.done = self.done.saturating_add(bytes);
        if self.done - self.reported >= PROGRESS_STEP {
            self.emit()?;
        }
        Ok(())
    }

    fn finish(&mut self) -> Result<(), ApiError> {
        if self.done > self.reported {
            self.emit()?;
        }
        Ok(())
    }
}

fn api_err_to_py(err: ApiError) -> PyErr {
    match err {
        ApiError::Core(e) => crate::to_py_err(e),
        ApiError::Value(msg) => PyValueError::new_err(msg),
    }
}

fn parse_input(kind: &str, path: &str) -> Result<Input, ApiError> {
    match kind {
        "file" => Ok(Input::File(PathBuf::from(path))),
        "directory" => Ok(Input::Directory(PathBuf::from(path))),
        "sheet" => Ok(Input::Sheet(PathBuf::from(path))),
        _ => {
            let msg = format!("unknown sample kind '{kind}'; use file, directory or sheet");
            Err(ApiError::Value(msg))
        }
    }
}

fn parse_preset(raw: &str) -> Result<Preset, ApiError> {
    match raw {
        "virus" => Ok(Preset::Virus),
        "assembly" => Ok(Preset::Assembly),
        _ => Err(ApiError::Value(format!("unknown preset '{raw}'"))),
    }
}

fn resolve_k(req: &RunRequest, class: &Class) -> Result<(u8, Width, KSelection), ApiError> {
    let (k, selection) = match req.config.k {
        KChoice::Fixed(k) => (
            k,
            KSelection {
                mode: "fixed",
                reason: None,
                evaluated: vec![],
            },
        ),
        KChoice::Auto => {
            let samples = read_samples(class, req.config.layout)?;
            let choice = auto_k(
                Path::new(&req.reference),
                &samples,
                req.config.strand,
                req.config.frequency,
                req.config.ambiguous,
            )?;
            drop(samples);
            let k = u8::try_from(choice.k).map_err(|_| {
                let msg = format!("k out of u8 range: {}", choice.k);
                ApiError::Core(GramepError::Internal(msg))
            })?;
            let selection = KSelection {
                mode: "auto",
                reason: Some(choice.reason.as_str()),
                evaluated: choice.evaluated,
            };
            (k, selection)
        }
    };
    let width = validate_k(k as usize)?;
    Ok((k, width, selection))
}

fn accumulate_class<K: KmerBits>(
    class: &Class,
    k: usize,
    config: &Config,
    tmpdir: &Path,
    include: Option<&BTreeSet<String>>,
    pool: &mut StabilityPool<K>,
    progress: &mut Progress<'_>,
) -> Result<PartitionedAccumulator<K>, ApiError> {
    let p = if config.memory_bytes.is_some() { 64 } else { 1 };
    let budget = config.memory_bytes.unwrap_or(u64::MAX);
    let mut acc =
        PartitionedAccumulator::new(p, budget, tmpdir, k, config.strand, config.ambiguous);
    let mut seen: HashSet<String> = HashSet::new();
    for source in &class.samples {
        let path = match source {
            SampleSource::Records { path } | SampleSource::File { path, .. } => path,
        };
        if config.layout == Layout::RecordsAreSamples {
            let mut progress_err: Option<ApiError> = None;
            let res = for_each_record(path, |id, seq| {
                if let Some(set) = include {
                    seen.insert(id.to_string());
                    if !set.contains(id) {
                        return Ok(());
                    }
                }
                acc.add_sample(&[seq])?;
                pool.offer_with(|| {
                    Ok(sample_kmers::<K>(
                        &[seq],
                        k,
                        config.strand,
                        config.ambiguous,
                    ))
                })?;
                if let Err(err) = progress.add(seq.len() as u64) {
                    progress_err = Some(err);
                    return Err(GramepError::Internal(String::new()));
                }
                Ok(())
            });
            if let Some(err) = progress_err {
                return Err(err);
            }
            res?;
        } else {
            let name = match source {
                SampleSource::File { name, .. } => name.clone(),
                SampleSource::Records { path } => class_name(path),
            };
            let included = match include {
                Some(set) => {
                    seen.insert(name.clone());
                    set.contains(&name)
                }
                None => true,
            };
            if included {
                let mut seqs: Vec<Vec<u8>> = Vec::new();
                for_each_record(path, |_id, seq| {
                    seqs.push(seq.to_vec());
                    Ok(())
                })?;
                let slices: Vec<&[u8]> = seqs.iter().map(Vec::as_slice).collect();
                acc.add_sample(&slices)?;
                pool.offer_with(|| {
                    Ok(sample_kmers::<K>(
                        &slices,
                        k,
                        config.strand,
                        config.ambiguous,
                    ))
                })?;
                let bytes: u64 = seqs.iter().map(|s| s.len() as u64).sum();
                progress.add(bytes)?;
            } else {
                for_each_record(path, |_id, _seq| Ok(()))?;
            }
        }
    }
    progress.finish()?;
    if let Some(set) = include {
        let missing: Vec<&str> = set
            .iter()
            .filter(|id| !seen.contains(*id))
            .map(String::as_str)
            .collect();
        if !missing.is_empty() {
            let msg = format!("unknown sample id(s): {}", missing.join(", "));
            return Err(ApiError::Value(msg));
        }
    }
    if acc.n_samples() < 2 {
        return Err(ApiError::Core(GramepError::TooFewSamples {
            class: class.name.clone(),
            n: acc.n_samples() as usize,
        }));
    }
    Ok(acc)
}

fn write_kmers_tsv<K: KmerBits>(
    path: &Path,
    acc: &mut PartitionedAccumulator<K>,
    refset: &RefSet<K>,
    threshold: u64,
    frequency: Frequency,
    k: usize,
    rescued: &[(K, u64)],
) -> Result<(), ApiError> {
    let io_err = |source| GramepError::Io {
        path: path.to_path_buf(),
        source,
    };
    let file = File::create(path).map_err(io_err)?;
    let mut writer = BufWriter::new(file);
    writeln!(writer, "kmer\tcount\tclass").map_err(io_err)?;
    acc.for_each_entry(|kmer, prevalence, total| {
        let count = match frequency {
            Frequency::Prevalence => u64::from(prevalence),
            Frequency::Total => total,
        };
        let label = if count < threshold {
            if rescued.binary_search_by_key(&kmer, |&(x, _)| x).is_ok() {
                "exclusive_callable"
            } else {
                "below_threshold"
            }
        } else if refset.contains(kmer) {
            "informative_shared"
        } else {
            "exclusive"
        };
        writeln!(writer, "{}\t{count}\t{label}", kmer.unpack(k)).map_err(io_err)
    })?;
    writer.flush().map_err(io_err)?;
    Ok(())
}

fn format_threshold_tsv<K>(sel: &Selection<K>) -> String {
    let header = "count_value\tn_kmers\tcumulative_kmers\tentropy_sum\tselected\n";
    let mut out = String::from(header);
    for point in &sel.threshold.curve {
        let selected = u8::from(point.count_value >= sel.threshold.value);
        let _ = writeln!(
            out,
            "{}\t{}\t{}\t{:.6}\t{selected}",
            point.count_value, point.n_kmers, point.cumulative_kmers, point.entropy_sum
        );
    }
    out
}

/// Peak resident set size of this process in bytes (`VmHWM` of `/proc/self/status`),
/// or 0 where it is not available.
fn peak_rss_bytes() -> u64 {
    let Ok(status) = std::fs::read_to_string("/proc/self/status") else {
        return 0;
    };
    for line in status.lines() {
        let Some(rest) = line.strip_prefix("VmHWM:") else {
            continue;
        };
        let Some(kb_str) = rest.split_whitespace().next() else {
            return 0;
        };
        let Ok(kb) = kb_str.parse::<u64>() else {
            return 0;
        };
        return kb.saturating_mul(1024);
    }
    0
}

fn digest_entry(path: &Path) -> Result<serde_json::Value, ApiError> {
    let sha256 = sha256_file(path)?;
    Ok(serde_json::json!({
        "path": path.display().to_string(),
        "sha256": sha256,
    }))
}

fn sample_digests(class: &Class) -> Result<Vec<serde_json::Value>, ApiError> {
    let mut seen = HashSet::new();
    let mut files = Vec::new();
    for source in &class.samples {
        let path = match source {
            SampleSource::Records { path } | SampleSource::File { path, .. } => path.as_path(),
        };
        if seen.insert(path) {
            files.push(digest_entry(path)?);
        }
    }
    Ok(files)
}

fn format_run_json<K: KmerBits>(
    req: &RunRequest,
    class: &Class,
    acc: &mut PartitionedAccumulator<K>,
    sel: &Selection<K>,
    meta: &RunMeta<'_>,
) -> Result<String, ApiError> {
    let mut parameters = req.config.clone();
    parameters.k = KChoice::Fixed(meta.k);
    let n_distinct_kmers = acc.n_distinct()?;
    let command_name = match meta.command {
        Command::OnlyKmers => "get-only-kmers",
        Command::Mutations => "get-mutations",
    };
    let reference = digest_entry(Path::new(&req.reference))?;
    let sample_files = sample_digests(class)?;
    let annotation = req
        .annotation
        .as_deref()
        .map(|p| digest_entry(Path::new(p)))
        .transpose()?;
    let mut counts = serde_json::json!({
        "n_samples": acc.n_samples(),
        "n_distinct_kmers": n_distinct_kmers,
        "threshold": sel.threshold.value,
        "classical_threshold": sel.threshold.classical,
        "threshold_levels": sel.threshold.levels,
        "n_informative": sel.n_informative,
        "n_exclusive": sel.exclusive.len(),
        "n_shared_informative": sel.shared_informative,
        "skipped_windows": acc.skipped_windows(),
        "dropped_records": acc.dropped_records(),
    });
    if let (Some(map), Some((n_events, n_signals, n_unplaced, n_uncovered_events))) =
        (counts.as_object_mut(), meta.calls)
    {
        map.insert("n_events".to_string(), serde_json::json!(n_events));
        map.insert("n_signals".to_string(), serde_json::json!(n_signals));
        map.insert("n_unplaced".to_string(), serde_json::json!(n_unplaced));
        map.insert(
            "n_uncovered_events".to_string(),
            serde_json::json!(n_uncovered_events),
        );
    }
    if let (Some(map), Some((n_rescued, max_ambiguous_samples))) =
        (counts.as_object_mut(), meta.rescue)
    {
        map.insert("n_rescued".to_string(), serde_json::json!(n_rescued));
        map.insert(
            "max_ambiguous_samples".to_string(),
            serde_json::json!(max_ambiguous_samples),
        );
    }
    let wall_seconds = if meta.timing.reproducible {
        None
    } else {
        let secs = meta.timing.clock.elapsed().as_secs_f64();
        Some((secs * 1000.0).round() / 1000.0)
    };
    let peak_rss = if meta.timing.reproducible {
        None
    } else {
        Some(peak_rss_bytes())
    };
    let mut payload = serde_json::json!({
        "version": gramep_core::VERSION,
        "command": command_name,
        "preset": meta.preset,
        "parameters": parameters,
        "k_selection": {
            "mode": meta.k_selection.mode,
            "value": meta.k,
            "reason": meta.k_selection.reason,
            "evaluated": meta.k_selection.evaluated,
        },
        "seed": parameters.seed,
        "inputs": {
            "reference": reference,
            "samples": {
                "kind": req.kind,
                "path": req.path,
                "files": sample_files,
            },
            "annotation": annotation,
        },
        "class": class.name,
        "counts": counts,
        "stability": {
            "pool": meta.stability.pool,
            "scale": meta.stability.scale,
        },
        "warnings": meta.warnings,
        "started": utc_timestamp(meta.timing.started),
        "wall_seconds": wall_seconds,
        "peak_rss_bytes": peak_rss,
        "peak_tmp_bytes": acc.peak_tmp_bytes(),
    });
    if let (Some(map), Some(density)) = (payload.as_object_mut(), &meta.density) {
        map.insert(
            "density".to_string(),
            serde_json::json!({
                "window": density.window,
                "model": density.model,
                "nb_fallback": density.nb_fallback,
                "nb_size": density.nb_size,
                "nb_rate": density.nb_rate,
                "n_windows": density.n_windows,
                "n_masked": density.n_masked,
                "n_islands": density.n_islands,
            }),
        );
    }
    let mut json = serde_json::to_string_pretty(&payload)
        .map_err(|e| ApiError::Core(GramepError::Internal(e.to_string())))?;
    json.push('\n');
    Ok(json)
}

fn read_samples(class: &Class, layout: Layout) -> Result<ClassSamples, ApiError> {
    let mut samples = Vec::new();
    for source in &class.samples {
        let path = match source {
            SampleSource::Records { path } | SampleSource::File { path, .. } => path.as_path(),
        };
        if layout == Layout::RecordsAreSamples {
            for_each_record(path, |id, seq| {
                samples.push((id.to_string(), vec![seq.to_vec()]));
                Ok(())
            })?;
        } else {
            let name = match source {
                SampleSource::File { name, .. } => name.clone(),
                SampleSource::Records { path } => class_name(path),
            };
            let mut contigs = Vec::new();
            for_each_record(path, |_id, seq| {
                contigs.push(seq.to_vec());
                Ok(())
            })?;
            samples.push((name, contigs));
        }
    }
    Ok(samples)
}

/// The samples of a class, read from disk on every pass.
struct ClassSource<'a> {
    class: &'a Class,
    layout: Layout,
}

impl gramep_core::call::SampleSource for ClassSource<'_> {
    fn for_each_chunk(
        &self,
        chunk: usize,
        f: &mut dyn FnMut(&[Sample]) -> Result<(), GramepError>,
    ) -> Result<(), GramepError> {
        let step = chunk.max(1);
        let mut buf: Vec<Sample> = Vec::with_capacity(step.min(1024));
        for source in &self.class.samples {
            let path = match source {
                SampleSource::Records { path } | SampleSource::File { path, .. } => path.as_path(),
            };
            if self.layout == Layout::RecordsAreSamples {
                for_each_record(path, |id, seq| {
                    buf.push((id.to_string(), vec![seq.to_vec()]));
                    if buf.len() == step {
                        f(&buf)?;
                        buf.clear();
                    }
                    Ok(())
                })?;
            } else {
                let name = match source {
                    SampleSource::File { name, .. } => name.clone(),
                    SampleSource::Records { path } => class_name(path),
                };
                let mut contigs = Vec::new();
                for_each_record(path, |_id, seq| {
                    contigs.push(seq.to_vec());
                    Ok(())
                })?;
                buf.push((name, contigs));
                if buf.len() == step {
                    f(&buf)?;
                    buf.clear();
                }
            }
        }
        if !buf.is_empty() {
            f(&buf)?;
        }
        Ok(())
    }
}

fn write_output(path: &Path, content: &str) -> Result<(), ApiError> {
    std::fs::write(path, content).map_err(|source| {
        ApiError::Core(GramepError::Io {
            path: path.to_path_buf(),
            source,
        })
    })
}

fn rescue_candidates<K: KmerBits>(
    acc: &mut PartitionedAccumulator<K>,
    refset: &RefSet<K>,
    threshold: u64,
    min_count: u64,
) -> Result<Vec<(K, u64)>, GramepError> {
    let mut out = Vec::new();
    acc.for_each_entry(|kmer, prevalence, _total| {
        let count = u64::from(prevalence);
        if !refset.contains(kmer) && count >= min_count && count < threshold {
            out.push((kmer, count));
        }
        Ok(())
    })?;
    out.sort_unstable_by_key(|&(kmer, _)| kmer);
    Ok(out)
}

fn run_with_width<K: KmerBits>(
    req: &RunRequest,
    class: &Class,
    annotation: Option<&Annotation>,
    mut meta: RunMeta<'_>,
) -> Result<Summary, ApiError> {
    let k = meta.k as usize;
    let outdir = Path::new(&req.outdir);
    std::fs::create_dir_all(outdir).map_err(|source| {
        ApiError::Core(GramepError::Io {
            path: outdir.to_path_buf(),
            source,
        })
    })?;
    let mut pool = StabilityPool::<K>::new(POOL_SIZE, SKETCH_TARGET, req.config.seed);
    let mut progress = Progress::new(req.progress.as_ref());
    let mut acc = accumulate_class::<K>(
        class,
        k,
        &req.config,
        outdir,
        req.include_ids.as_ref(),
        &mut pool,
        &mut progress,
    )?;
    let refset = RefSet::<K>::build(Path::new(&req.reference), k, req.config.strand)?;
    let sel = acc.select(&refset, req.config.frequency, req.config.cut)?;
    let eligible = req.config.frequency == Frequency::Prevalence
        && req.config.ambiguous == Ambiguous::SkipKmer
        && req.include_ids.is_none();
    let has_ambiguous = acc.skipped_windows() > 0;

    let class_dir = outdir.join(&class.name);
    std::fs::create_dir_all(&class_dir).map_err(|source| {
        ApiError::Core(GramepError::Io {
            path: class_dir.clone(),
            source,
        })
    })?;

    let threshold_tsv = format_threshold_tsv(&sel);
    write_output(&class_dir.join("threshold.tsv"), &threshold_tsv)?;

    let pool_positions: Vec<u64> = pool.positions().to_vec();
    let pool_kmers: Vec<K> = if eligible && has_ambiguous {
        pool.absent_kmers(&refset)
    } else {
        Vec::new()
    };

    let (calls, rescue, density, rescued, masks) = if meta.command == Command::Mutations {
        let reference = Reference::load(Path::new(&req.reference))?;
        let source = ClassSource {
            class,
            layout: req.config.layout,
        };
        let exclusive: Vec<K> = sel.exclusive.iter().map(|&(kmer, _)| kmer).collect();
        let (calls, rescued, max_ambiguous, masks) = if eligible {
            let threshold = sel.threshold.value;
            let n_samples = acc.n_samples();
            let mut candidates =
                |min_count: u64| rescue_candidates(&mut acc, &refset, threshold, min_count);
            let rule = CallableRule {
                threshold,
                n_samples,
                candidates: &mut candidates,
                pool_positions: &pool_positions,
                pool_kmers: &pool_kmers,
            };
            let res = call_class_rescued(
                &reference,
                &refset,
                &exclusive,
                k,
                req.config.strand,
                &source,
                rule,
            )?;
            (res.calls, res.rescued, res.max_ambiguous, res.masks)
        } else {
            let (calls, _) = call_class_on_demand(
                &reference,
                &refset,
                &exclusive,
                k,
                req.config.strand,
                &source,
            )?;
            (calls, Vec::new(), 0, Vec::new())
        };
        let hits = annotation
            .map(|a| annotate(a, &reference, &calls))
            .unwrap_or_default();
        let mutations_tsv = gramep_core::io::tsv::mutations(&reference, &calls, &hits);
        let per_sample_tsv = gramep_core::io::tsv::per_sample(&reference, &calls);
        let signals_tsv = gramep_core::io::tsv::signals(&reference, &calls);
        let mutations_vcf = gramep_core::io::vcf::render(&reference, &calls);
        let mutations_bed = gramep_core::io::bed::mutations(&reference, &calls);
        let consensus_fasta = gramep_core::io::consensus::render(&reference, &calls);
        write_output(&class_dir.join("mutations.tsv"), &mutations_tsv)?;
        write_output(&class_dir.join("per_sample.tsv"), &per_sample_tsv)?;
        write_output(&class_dir.join("structural_signals.tsv"), &signals_tsv)?;
        write_output(&class_dir.join("mutations.vcf"), &mutations_vcf)?;
        write_output(&class_dir.join("mutations.bed"), &mutations_bed)?;
        write_output(&class_dir.join("consensus.fasta"), &consensus_fasta)?;

        let longest = reference
            .contigs()
            .iter()
            .map(|c| c.seq.len())
            .max()
            .unwrap_or(0);
        let w = req.config.window.unwrap_or_else(|| default_window(longest));
        let sites: Vec<(usize, usize)> = calls
            .events
            .iter()
            .map(|e| (e.event.contig as usize, e.event.pos as usize))
            .collect();
        let callable = callable_counts(&reference, &refset, w);
        let wins = windows(&reference, &sites, &callable, w);
        let hs = hotspots(&wins, req.config.hotspot_model);
        let density_bedgraph = gramep_core::density::render_bedgraph(&reference, &wins);
        let hotspots_tsv = gramep_core::hotspot::render_tsv(&reference, &hs);
        let hotspots_bed = gramep_core::hotspot::render_bed(&reference, &hs);
        write_output(&class_dir.join("density.bedGraph"), &density_bedgraph)?;
        write_output(&class_dir.join("hotspots.tsv"), &hotspots_tsv)?;
        write_output(&class_dir.join("hotspots.bed"), &hotspots_bed)?;
        let n_masked = wins.iter().filter(|win| win.masked).count();
        let density_meta = DensityMeta {
            window: w,
            model: req.config.hotspot_model,
            nb_fallback: hs.nb_fallback,
            nb_size: hs.nb_size,
            nb_rate: hs.nb_rate,
            n_windows: wins.len(),
            n_masked,
            n_islands: hs.islands.len(),
        };

        let n_signals = calls
            .signals
            .iter()
            .filter(|s| s.status == SignalStatus::Placed)
            .count();
        let n_unplaced = calls
            .signals
            .iter()
            .filter(|s| s.status == SignalStatus::Unplaced)
            .count();
        let n_uncovered = calls.stats.uncovered_events;
        let rescue_meta = eligible.then_some((rescued.len(), max_ambiguous));
        (
            Some((calls.events.len(), n_signals, n_unplaced, n_uncovered)),
            rescue_meta,
            Some(density_meta),
            rescued,
            masks,
        )
    } else if eligible && has_ambiguous {
        let reference = Reference::load(Path::new(&req.reference))?;
        let source = ClassSource {
            class,
            layout: req.config.layout,
        };
        let exclusive: Vec<K> = sel.exclusive.iter().map(|&(kmer, _)| kmer).collect();
        let threshold = sel.threshold.value;
        let n_samples = acc.n_samples();
        let mut candidates =
            |min_count: u64| rescue_candidates(&mut acc, &refset, threshold, min_count);
        let rule = CallableRule {
            threshold,
            n_samples,
            candidates: &mut candidates,
            pool_positions: &pool_positions,
            pool_kmers: &pool_kmers,
        };
        let res = rescue_class(
            &reference,
            &refset,
            &exclusive,
            k,
            req.config.strand,
            &source,
            rule,
        )?;
        let rescue_meta = Some((res.rescued.len(), res.max_ambiguous));
        (None, rescue_meta, None, res.rescued, res.masks)
    } else {
        let rescue_meta = eligible.then_some((0, 0));
        (None, rescue_meta, None, Vec::new(), Vec::new())
    };

    let n_samples = acc.n_samples() as usize;
    let rescued_keys: Vec<K> = rescued.iter().map(|&(kmer, _)| kmer).collect();
    let stability_rule = StabilityRule {
        rescued: &rescued_keys,
        masks: &masks,
    };
    let rows = stability_rows(
        &class.name,
        n_samples,
        &pool,
        &sel,
        &refset,
        req.config.frequency,
        req.config.cut,
        req.config.seed,
        eligible.then_some(&stability_rule),
    )?;
    let stability = StabilityMeta {
        pool: pool.len(),
        scale: pool.scale(),
    };
    drop(pool);
    let warnings: Vec<String> = low_confidence(&rows, n_samples).into_iter().collect();
    let stability_tsv = render_tsv(&rows);
    write_output(&class_dir.join("stability.tsv"), &stability_tsv)?;

    write_kmers_tsv(
        &class_dir.join("kmers.tsv"),
        &mut acc,
        &refset,
        sel.threshold.value,
        req.config.frequency,
        k,
        &rescued,
    )?;

    meta.calls = calls;
    meta.rescue = rescue;
    meta.density = density;
    meta.stability = stability;
    meta.warnings = warnings;
    let run_json = format_run_json(req, class, &mut acc, &sel, &meta)?;
    write_output(&class_dir.join("run.json"), &run_json)?;

    let (n_events, n_signals, n_unplaced, _) = calls.unwrap_or((0, 0, 0, 0));

    Ok(Summary {
        threshold: sel.threshold.value,
        n_informative: sel.n_informative,
        n_exclusive: sel.exclusive.len(),
        n_samples: acc.n_samples(),
        k,
        k_reason: meta.k_selection.reason,
        warnings: meta.warnings,
        n_events,
        n_signals,
        n_unplaced,
    })
}

fn run_class(req: &RunRequest, command: Command) -> Result<Summary, ApiError> {
    let sde = source_date_epoch();
    let timing = Timing {
        started: sde.unwrap_or_else(now_secs),
        reproducible: sde.is_some(),
        clock: Instant::now(),
    };
    if command == Command::Mutations && req.config.step != 1 {
        return Err(ApiError::Core(GramepError::StepUnsupported {
            step: req.config.step,
        }));
    }
    let annotation = if command == Command::Mutations {
        req.annotation
            .as_deref()
            .map(|p| Annotation::load(Path::new(p)))
            .transpose()?
    } else {
        None
    };
    let requested_preset = req.preset.as_deref().map(parse_preset).transpose()?;
    if req.config.step != 1 {
        return Err(ApiError::Value("only step 1 is supported".to_string()));
    }
    if req.config.threads == Some(0) {
        return Err(ApiError::Value("threads must be at least 1".to_string()));
    }
    let set = resolve(&req.input)?;
    let class_count = set.classes.len();
    let mut classes = set.classes.into_iter();
    let class = match (classes.next(), classes.next()) {
        (Some(class), None) => class,
        _ => {
            let msg =
                format!("the input has {class_count} classes; this command handles one class");
            return Err(ApiError::Value(msg));
        }
    };
    let preset = requested_preset.unwrap_or(set.preset);
    let run = || {
        let (k_u8, width, k_selection) = resolve_k(req, &class)?;
        let meta = RunMeta {
            k: k_u8,
            k_selection: &k_selection,
            preset,
            command,
            timing: &timing,
            calls: None,
            rescue: None,
            density: None,
            stability: StabilityMeta {
                pool: 0,
                scale: 1.0,
            },
            warnings: Vec::new(),
        };
        match width {
            Width::Narrow => run_with_width::<u64>(req, &class, annotation.as_ref(), meta),
            Width::Wide => run_with_width::<u128>(req, &class, annotation.as_ref(), meta),
        }
    };
    match req.config.threads {
        Some(n) => {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(n)
                .build()
                .map_err(|e| ApiError::Value(format!("cannot start {n} threads: {e}")))?;
            pool.install(run)
        }
        None => run(),
    }
}

fn build_request(
    reference: String,
    samples: (String, String),
    config_json: String,
    outdir: String,
    preset: Option<String>,
    annotation: Option<String>,
    include_ids: Option<Vec<String>>,
) -> PyResult<RunRequest> {
    let (kind, path) = samples;
    let input = parse_input(&kind, &path).map_err(api_err_to_py)?;
    let config: Config = serde_json::from_str(&config_json).map_err(|e| {
        let msg = format!("invalid configuration: {e}");
        PyValueError::new_err(msg)
    })?;
    let include_ids = include_ids.map(|ids| ids.into_iter().collect());
    Ok(RunRequest {
        reference,
        kind,
        path,
        input,
        config,
        outdir,
        preset,
        annotation,
        include_ids,
        progress: None,
    })
}

fn summary_to_dict<'py>(py: Python<'py>, summary: &Summary) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    dict.set_item("threshold", summary.threshold)?;
    dict.set_item("n_informative", summary.n_informative)?;
    dict.set_item("n_exclusive", summary.n_exclusive)?;
    dict.set_item("n_samples", summary.n_samples)?;
    dict.set_item("k", summary.k)?;
    dict.set_item("k_reason", summary.k_reason)?;
    dict.set_item("warnings", &summary.warnings)?;
    Ok(dict)
}

/// Runs exclusive k-mer selection for one class and writes `kmers.tsv`,
/// `threshold.tsv` and `run.json` under `<outdir>/<class>/`.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
#[pyo3(signature = (reference, samples, config_json, outdir, preset = None, include_ids = None, progress = None))]
pub fn exclusive_kmers<'py>(
    py: Python<'py>,
    reference: String,
    samples: (String, String),
    config_json: String,
    outdir: String,
    preset: Option<String>,
    include_ids: Option<Vec<String>>,
    progress: Option<Py<PyAny>>,
) -> PyResult<Bound<'py, PyDict>> {
    let mut req = build_request(
        reference,
        samples,
        config_json,
        outdir,
        preset,
        None,
        include_ids,
    )?;
    req.progress = progress;
    let summary = py
        .detach(|| run_class(&req, Command::OnlyKmers))
        .map_err(api_err_to_py)?;
    summary_to_dict(py, &summary)
}

/// Selects exclusive k-mers and calls the mutations of one class; writes the k-mer tables,
/// `mutations.tsv`, `per_sample.tsv` and `structural_signals.tsv` under `<outdir>/<class>/`.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
#[pyo3(signature = (reference, samples, config_json, outdir, preset = None, annotation = None, progress = None))]
pub fn call_mutations<'py>(
    py: Python<'py>,
    reference: String,
    samples: (String, String),
    config_json: String,
    outdir: String,
    preset: Option<String>,
    annotation: Option<String>,
    progress: Option<Py<PyAny>>,
) -> PyResult<Bound<'py, PyDict>> {
    let mut req = build_request(
        reference,
        samples,
        config_json,
        outdir,
        preset,
        annotation,
        None,
    )?;
    req.progress = progress;
    let summary = py
        .detach(|| run_class(&req, Command::Mutations))
        .map_err(api_err_to_py)?;
    let dict = summary_to_dict(py, &summary)?;
    dict.set_item("n_events", summary.n_events)?;
    dict.set_item("n_signals", summary.n_signals)?;
    dict.set_item("n_unplaced", summary.n_unplaced)?;
    Ok(dict)
}

struct MatrixOutput {
    matrix: CountMatrix,
    n_rows: usize,
    sample_ids: Vec<String>,
    sample_classes: Vec<String>,
    kmers: Vec<String>,
}

fn to_le_bytes_vec<T: Copy, const N: usize>(values: &[T], encode: fn(T) -> [u8; N]) -> Vec<u8> {
    let mut out = Vec::with_capacity(values.len() * N);
    for &v in values {
        out.extend_from_slice(&encode(v));
    }
    out
}

fn matrix_with_width<K: KmerBits + Send + Sync>(
    input: &Input,
    kmers: &[String],
    k: usize,
    config: &Config,
) -> Result<MatrixOutput, ApiError> {
    let mut packed: Vec<K> = Vec::with_capacity(kmers.len());
    for s in kmers {
        let upper = s.to_ascii_uppercase();
        let kmer = K::pack(upper.as_bytes())
            .ok_or_else(|| ApiError::Value(format!("invalid k-mer '{s}'")))?;
        let kmer = match config.strand {
            Strand::Canonical => kmer.canonical(k),
            Strand::Stranded => kmer,
        };
        packed.push(kmer);
    }
    packed.sort_unstable();
    packed.dedup();

    let set = resolve(input)?;
    let mut all_samples: ClassSamples = Vec::new();
    let mut sample_classes: Vec<String> = Vec::new();
    for class in &set.classes {
        let class_samples = read_samples(class, config.layout)?;
        for _ in 0..class_samples.len() {
            sample_classes.push(class.name.clone());
        }
        all_samples.extend(class_samples);
    }
    let n_rows = all_samples.len();
    let sample_ids: Vec<String> = all_samples.iter().map(|(name, _)| name.clone()).collect();
    let matrix = gramep_core::features::count_matrix(&all_samples, &packed, k, config.strand)?;
    let col_kmers: Vec<String> = packed.iter().map(|kmer| kmer.unpack(k)).collect();
    Ok(MatrixOutput {
        matrix,
        n_rows,
        sample_ids,
        sample_classes,
        kmers: col_kmers,
    })
}

/// Counts the given k-mers in every sample; returns CSR buffers (little-endian).
#[pyfunction]
#[pyo3(signature = (samples, kmers, config_json))]
pub fn count_matrix<'py>(
    py: Python<'py>,
    samples: (String, String),
    kmers: Vec<String>,
    config_json: String,
) -> PyResult<Bound<'py, PyDict>> {
    let (kind, path) = samples;
    let input = parse_input(&kind, &path).map_err(api_err_to_py)?;
    let config: Config = serde_json::from_str(&config_json).map_err(|e| {
        let msg = format!("invalid configuration: {e}");
        PyValueError::new_err(msg)
    })?;
    let Some(first) = kmers.first() else {
        return Err(PyValueError::new_err("no k-mers given"));
    };
    let k = first.len();
    if kmers.iter().any(|s| s.len() != k) {
        let msg = "k-mers must all have the same length";
        return Err(PyValueError::new_err(msg));
    }
    let width = validate_k(k).map_err(|e| api_err_to_py(ApiError::Core(e)))?;
    let out = py
        .detach(|| match width {
            Width::Narrow => matrix_with_width::<u64>(&input, &kmers, k, &config),
            Width::Wide => matrix_with_width::<u128>(&input, &kmers, k, &config),
        })
        .map_err(api_err_to_py)?;

    let indptr = to_le_bytes_vec(&out.matrix.indptr, i64::to_le_bytes);
    let indices = to_le_bytes_vec(&out.matrix.indices, i32::to_le_bytes);
    let data = to_le_bytes_vec(&out.matrix.data, u32::to_le_bytes);

    let dict = PyDict::new(py);
    dict.set_item("indptr", PyBytes::new(py, &indptr))?;
    dict.set_item("indices", PyBytes::new(py, &indices))?;
    dict.set_item("data", PyBytes::new(py, &data))?;
    dict.set_item("n_rows", out.n_rows)?;
    dict.set_item("n_cols", out.matrix.n_cols)?;
    dict.set_item("sample_ids", out.sample_ids)?;
    dict.set_item("sample_classes", out.sample_classes)?;
    dict.set_item("kmers", out.kmers)?;
    Ok(dict)
}
