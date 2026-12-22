//! Anchor-based mutation calling: runs of non-reference k-mers and their flanks.

use std::collections::BTreeMap;

use rayon::prelude::*;
use sha2::{Digest, Sha256};

use crate::alphabet::{complement, decode, encode};
use crate::callable;
use crate::config::Strand;
use crate::error::GramepError;
use crate::kmer::{KmerBits, KmerIter};
use crate::normalize::normalize;
use crate::refindex::{Anchor, AnchorSource, OnDemand, RefSet, Reference};

/// A maximal run of consecutive k-mers absent from the reference, with valid reference
/// k-mers on both sides.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Run {
    /// Start (0-based, in the sample contig) of the first k-mer of the run.
    pub start: usize,
    /// Number of k-mers in the run.
    pub len: usize,
    /// Whether the run holds at least one exclusive k-mer.
    pub informative: bool,
}

impl Run {
    /// Start of the left flank k-mer (`start - 1`).
    pub fn left_flank(&self) -> usize {
        self.start.saturating_sub(1)
    }

    /// Start of the right flank k-mer (`start + len`).
    pub fn right_flank(&self) -> usize {
        self.start.saturating_add(self.len)
    }
}

/// Runs of one sample contig and the runs that were discarded.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct RunScan {
    /// Kept runs, in order of start.
    pub runs: Vec<Run>,
    /// Runs touching the start or the end of the contig.
    pub runs_discarded_edge: u64,
    /// Runs next to a window holding an ambiguous byte.
    pub runs_discarded_ambiguous: u64,
}

#[derive(Debug, Clone, Copy)]
struct OpenRun {
    start: usize,
    last: usize,
    informative: bool,
    left_valid: bool,
}

fn close_run(run: OpenRun, right_valid: bool, last_window: usize, scan: &mut RunScan) {
    if run.start == 0 || run.last == last_window {
        scan.runs_discarded_edge = scan.runs_discarded_edge.saturating_add(1);
    } else if !run.left_valid || !right_valid {
        scan.runs_discarded_ambiguous = scan.runs_discarded_ambiguous.saturating_add(1);
    } else {
        scan.runs.push(Run {
            start: run.start,
            len: run.last.saturating_sub(run.start).saturating_add(1),
            informative: run.informative,
        });
    }
}

/// Finds the runs of `seq` (one sample contig). `exclusive` is the sorted list of
/// exclusive k-mers (canonical values in canonical mode).
pub fn find_runs<K: KmerBits>(
    seq: &[u8],
    k: usize,
    strand: Strand,
    refset: &RefSet<K>,
    exclusive: &[K],
) -> RunScan {
    let mut scan = RunScan::default();
    let last_window = seq.len().saturating_sub(k);
    let canonical = strand == Strand::Canonical;
    let mut prev_valid: Option<usize> = None;
    let mut open: Option<OpenRun> = None;

    for (start, kmer) in KmerIter::<K>::new(seq, k, canonical) {
        let adjacent_to_prev = prev_valid.is_some_and(|p| p + 1 == start);
        let is_ref = refset.contains(kmer);

        if let Some(mut run) = open.take() {
            if !adjacent_to_prev {
                close_run(run, false, last_window, &mut scan);
            } else if is_ref {
                close_run(run, true, last_window, &mut scan);
                prev_valid = Some(start);
                continue;
            } else {
                run.last = start;
                if !run.informative && exclusive.binary_search(&kmer).is_ok() {
                    run.informative = true;
                }
                open = Some(run);
                prev_valid = Some(start);
                continue;
            }
        }

        if !is_ref {
            open = Some(OpenRun {
                start,
                last: start,
                informative: exclusive.binary_search(&kmer).is_ok(),
                left_valid: adjacent_to_prev,
            });
        }
        prev_valid = Some(start);
    }

    if let Some(run) = open {
        close_run(run, false, last_window, &mut scan);
    }

    scan
}

/// A small variant on the forward strand of a reference contig.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Event {
    /// Contig index in the reference.
    pub contig: u32,
    /// 0-based position of the first reference base of the event.
    pub pos: u32,
    /// Reference bases.
    pub reference: Vec<u8>,
    /// Alternative bases.
    pub alt: Vec<u8>,
}

/// Where an event sits in the sample contig (see `extract_spanned_events`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct SampleSpan {
    /// First sample base of the event (for a deletion, the first base after the junction).
    pub lo: usize,
    /// One past the last sample base (equal to `lo` for a deletion).
    pub hi: usize,
}

/// Kind of a structural signal.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum SignalKind {
    /// Long deletion.
    Del,
    /// Long insertion.
    Ins,
    /// Flanks on opposite strands of one contig.
    Inv,
    /// Flanks on different contigs, or out of order on one contig.
    Bnd,
}

/// A structural signal: the two placed flanks of a run that has no small-event
/// description.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Signal {
    /// Kind.
    pub kind: SignalKind,
    /// Contig of the left flank.
    pub left_contig: u32,
    /// 0-based reference start of the left flank k-mer.
    pub left_pos: u32,
    /// Whether the left flank matched the reverse strand.
    pub left_reverse: bool,
    /// Contig of the right flank.
    pub right_contig: u32,
    /// 0-based reference start of the right flank k-mer.
    pub right_pos: u32,
    /// Whether the right flank matched the reverse strand.
    pub right_reverse: bool,
    /// For `Del` and `Ins`, `|Q|` and `|R|` difference in absolute value; 0 otherwise.
    pub length: u64,
}

/// What a run gives.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum RunOutcome {
    /// Events found between the two placed flanks (possibly none).
    Events(Vec<Event>),
    /// A structural signal: the run has no small-event description.
    Signal(Signal),
    /// A flank could not be placed on a unique reference k-mer within 32 steps.
    Unplaced,
    /// An internal inconsistency (index out of range, overflow); not expected in practice.
    Unsupported,
}

/// `RunOutcome` with the sample span of every event.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SpannedOutcome {
    /// Events found between the two placed flanks (possibly none).
    Events(Vec<(Event, SampleSpan)>),
    /// A structural signal: the run has no small-event description.
    Signal(Signal),
    /// A flank could not be placed on a unique reference k-mer within 32 steps.
    Unplaced,
    /// An internal inconsistency (index out of range, overflow); not expected in practice.
    Unsupported,
}

/// Maximum number of extra windows tried when a flank is not unique.
pub const MAX_WALK: usize = 32;

/// Consecutive collinear anchored windows needed to accept a flank (the flank window
/// and the windows beyond it, going outward).
pub const ANCHOR_SPAN: usize = 6;

fn solid_anchor<K: KmerBits, A: AnchorSource<K> + ?Sized>(
    seq: &[u8],
    w: usize,
    step_left: bool,
    k: usize,
    positions: &A,
) -> Option<Anchor> {
    let a = positions.anchor(window_kmer(seq, w, k)?)?;
    let a_pos = i64::from(a.pos);
    for j in 1..ANCHOR_SPAN {
        let Some(ww) = (if step_left {
            w.checked_sub(j)
        } else {
            w.checked_add(j)
        }) else {
            break;
        };
        let Some(end) = ww.checked_add(k) else {
            break;
        };
        let Some(window) = seq.get(ww..end) else {
            break;
        };
        let b = positions.anchor(K::pack(window)?)?;
        if b.contig != a.contig || b.reverse != a.reverse {
            return None;
        }
        let j_i = i64::try_from(j).ok()?;
        let d = if step_left == a.reverse { j_i } else { -j_i };
        if i64::from(b.pos) != a_pos + d {
            return None;
        }
    }
    Some(a)
}

/// Places the flank at window `start`, walking left (`step_left == true`) or right up to
/// `MAX_WALK` windows. A window is accepted only when it and the next `ANCHOR_SPAN - 1`
/// outward windows (up to the contig end) have collinear anchors. Returns the window used
/// and its anchor.
pub fn place_flank<K: KmerBits, A: AnchorSource<K> + ?Sized>(
    seq: &[u8],
    start: usize,
    step_left: bool,
    k: usize,
    positions: &A,
) -> Option<(usize, Anchor)> {
    for step in 0..=MAX_WALK {
        let w = if step_left {
            start.checked_sub(step)?
        } else {
            start.checked_add(step)?
        };
        let end = w.checked_add(k)?;
        if seq.get(w..end).is_none() {
            if step_left {
                continue;
            }
            return None;
        }
        if let Some(anchor) = solid_anchor(seq, w, step_left, k, positions) {
            return Some((w, anchor));
        }
    }
    None
}

fn oriented_window(raw: &[u8], reverse: bool) -> Option<Vec<u8>> {
    let mut out = Vec::with_capacity(raw.len());
    for &b in raw {
        let code = encode(b)?;
        let oriented = if reverse { complement(code) } else { code };
        out.push(decode(oriented));
    }
    if reverse {
        out.reverse();
    }
    Some(out)
}

const ALIGN_NEG: i64 = i64::MIN / 4;
const GAP_OPEN: i64 = 5;
const GAP_EXTEND: i64 = 1;
const STATE_M: u8 = 0;
const STATE_D: u8 = 1;
const STATE_I: u8 = 2;

#[derive(Clone, Copy)]
enum AlignCol {
    Match(u8, u8),
    Del,
    Ins(u8),
}

fn argmax3(m: i64, d: i64, i: i64) -> (i64, u8) {
    let mut best = (m, STATE_M);
    if d > best.0 {
        best = (d, STATE_D);
    }
    if i > best.0 {
        best = (i, STATE_I);
    }
    best
}

fn traceback(r: &[u8], q: &[u8], tb: &[u8], cols: usize, mut state: u8) -> Option<Vec<AlignCol>> {
    let mut i = r.len();
    let mut j = q.len();
    let mut out = Vec::with_capacity(i + j);
    while i > 0 || j > 0 {
        let cell = *tb.get(i.checked_mul(cols)?.checked_add(j)?)?;
        let shift = match state {
            STATE_M => 0,
            STATE_D => 2,
            STATE_I => 4,
            _ => return None,
        };
        let next_state = (cell >> shift) & 0b11;
        match state {
            STATE_M => {
                i = i.checked_sub(1)?;
                j = j.checked_sub(1)?;
                out.push(AlignCol::Match(*r.get(i)?, *q.get(j)?));
            }
            STATE_D => {
                i = i.checked_sub(1)?;
                out.push(AlignCol::Del);
            }
            STATE_I => {
                j = j.checked_sub(1)?;
                out.push(AlignCol::Ins(*q.get(j)?));
            }
            _ => return None,
        }
        state = next_state;
    }
    out.reverse();
    Some(out)
}

fn gotoh_columns(r: &[u8], q: &[u8]) -> Option<Vec<AlignCol>> {
    let n = r.len();
    let m = q.len();
    let cols = m.checked_add(1)?;
    let cells = n.checked_add(1)?.checked_mul(cols)?;
    let mut tb = vec![0u8; cells];

    let mut prev_m = vec![ALIGN_NEG; cols];
    let mut prev_d = vec![ALIGN_NEG; cols];
    let mut prev_i = vec![ALIGN_NEG; cols];
    let mut curr_m = vec![ALIGN_NEG; cols];
    let mut curr_d = vec![ALIGN_NEG; cols];
    let mut curr_i = vec![ALIGN_NEG; cols];

    *prev_m.get_mut(0)? = 0;
    for j in 1..=m {
        let j_off = i64::try_from(j - 1).ok()?;
        *prev_i.get_mut(j)? = -(GAP_OPEN + GAP_EXTEND * j_off);
        let pred = if j == 1 { STATE_M } else { STATE_I };
        *tb.get_mut(j)? = pred << 4;
    }

    for (i_idx, &rb) in r.iter().enumerate() {
        let i = i_idx + 1;
        let row_off = i.checked_mul(cols)?;
        let i_off = i64::try_from(i_idx).ok()?;
        *curr_m.get_mut(0)? = ALIGN_NEG;
        *curr_i.get_mut(0)? = ALIGN_NEG;
        *curr_d.get_mut(0)? = -(GAP_OPEN + GAP_EXTEND * i_off);
        let d_bound_pred = if i == 1 { STATE_M } else { STATE_D };
        *tb.get_mut(row_off)? = d_bound_pred << 2;

        for (j_idx, &qb) in q.iter().enumerate() {
            let j = j_idx + 1;
            let s = if rb == qb { 1 } else { -1 };
            let (m_best, m_pred) = argmax3(
                *prev_m.get(j_idx)?,
                *prev_d.get(j_idx)?,
                *prev_i.get(j_idx)?,
            );
            let (d_val, d_pred) = argmax3(
                *prev_m.get(j)? - GAP_OPEN,
                *prev_d.get(j)? - GAP_EXTEND,
                *prev_i.get(j)? - GAP_OPEN,
            );
            let (i_val, i_pred) = argmax3(
                *curr_m.get(j_idx)? - GAP_OPEN,
                *curr_d.get(j_idx)? - GAP_OPEN,
                *curr_i.get(j_idx)? - GAP_EXTEND,
            );
            *curr_m.get_mut(j)? = s + m_best;
            *curr_d.get_mut(j)? = d_val;
            *curr_i.get_mut(j)? = i_val;
            *tb.get_mut(row_off + j)? = m_pred | (d_pred << 2) | (i_pred << 4);
        }

        std::mem::swap(&mut prev_m, &mut curr_m);
        std::mem::swap(&mut prev_d, &mut curr_d);
        std::mem::swap(&mut prev_i, &mut curr_i);
    }

    let (_, end_state) = argmax3(*prev_m.get(m)?, *prev_d.get(m)?, *prev_i.get(m)?);
    traceback(r, q, &tb, cols, end_state)
}

fn normalized_event(
    contig: u32,
    contig_seq: &[u8],
    pos: usize,
    reference: &[u8],
    alt: &[u8],
) -> Option<Event> {
    let (norm_pos, reference, alt) = normalize(contig_seq, pos, reference, alt)?;
    let pos = u32::try_from(norm_pos).ok()?;
    Some(Event {
        contig,
        pos,
        reference,
        alt,
    })
}

fn alignment_events(
    contig: u32,
    contig_seq: &[u8],
    r0: usize,
    q0: usize,
    r: &[u8],
    q: &[u8],
) -> Option<Vec<(Event, SampleSpan)>> {
    let cols = gotoh_columns(r, q)?;
    let mut events = Vec::new();
    let mut i = 0usize;
    let mut j = 0usize;
    let mut idx = 0usize;

    while let Some(&col) = cols.get(idx) {
        match col {
            AlignCol::Match(rb, qb) => {
                if rb != qb {
                    let pos = u32::try_from(r0.checked_add(i)?).ok()?;
                    let lo = q0.checked_add(j)?;
                    let hi = lo.checked_add(1)?;
                    events.push((
                        Event {
                            contig,
                            pos,
                            reference: vec![rb],
                            alt: vec![qb],
                        },
                        SampleSpan { lo, hi },
                    ));
                }
                i += 1;
                j += 1;
                idx += 1;
            }
            AlignCol::Del => {
                let i0 = i;
                let mut len = 0usize;
                while matches!(cols.get(idx), Some(AlignCol::Del)) {
                    len += 1;
                    i += 1;
                    idx += 1;
                }
                let p = r0.checked_add(i0)?.checked_sub(1)?;
                let &anchor = contig_seq.get(p)?;
                let end = r0.checked_add(i0)?.checked_add(len)?;
                let ref_slice = contig_seq.get(p..end)?;
                let ev = normalized_event(contig, contig_seq, p, ref_slice, &[anchor])?;
                let lo = q0.checked_add(j)?;
                events.push((ev, SampleSpan { lo, hi: lo }));
            }
            AlignCol::Ins(_) => {
                let i0 = i;
                let p = r0.checked_add(i0)?.checked_sub(1)?;
                let &anchor = contig_seq.get(p)?;
                let mut alt_buf = vec![anchor];
                let j0 = j;
                while let Some(&AlignCol::Ins(qb)) = cols.get(idx) {
                    alt_buf.push(qb);
                    j += 1;
                    idx += 1;
                }
                let ev = normalized_event(contig, contig_seq, p, &[anchor], &alt_buf)?;
                let lo = q0.checked_add(j0)?;
                let hi = q0.checked_add(j)?;
                events.push((ev, SampleSpan { lo, hi }));
            }
        }
    }

    events.sort();
    Some(events)
}

fn indel_event(
    contig: u32,
    ref_seq: &[u8],
    r_start: usize,
    r_end: usize,
    q_start: usize,
    q: &[u8],
    r: &[u8],
) -> SpannedOutcome {
    if !q.is_empty() && !r.is_empty() {
        return alignment_events(contig, ref_seq, r_start, q_start, r, q)
            .map_or(SpannedOutcome::Unsupported, SpannedOutcome::Events);
    }
    let Some(p) = r_start.checked_sub(1) else {
        return SpannedOutcome::Unsupported;
    };
    let Some(&anchor) = ref_seq.get(p) else {
        return SpannedOutcome::Unsupported;
    };
    let alt_buf;
    let (ref_slice, alt_slice, span): (&[u8], &[u8], SampleSpan) = if q.is_empty() {
        let Some(s) = ref_seq.get(p..r_end) else {
            return SpannedOutcome::Unsupported;
        };
        alt_buf = vec![anchor];
        let lo = q_start;
        (s, &alt_buf, SampleSpan { lo, hi: lo })
    } else {
        let Some(hi) = q_start.checked_add(q.len()) else {
            return SpannedOutcome::Unsupported;
        };
        let mut buf = Vec::with_capacity(q.len().saturating_add(1));
        buf.push(anchor);
        buf.extend_from_slice(q);
        alt_buf = buf;
        let lo = q_start;
        (
            std::slice::from_ref(&anchor),
            &alt_buf,
            SampleSpan { lo, hi },
        )
    };
    let Some((norm_pos, reference, alt)) = normalize(ref_seq, p, ref_slice, alt_slice) else {
        return SpannedOutcome::Unsupported;
    };
    let Ok(pos) = u32::try_from(norm_pos) else {
        return SpannedOutcome::Unsupported;
    };
    let event = Event {
        contig,
        pos,
        reference,
        alt,
    };
    SpannedOutcome::Events(vec![(event, span)])
}

fn substitution_events(
    w: &[u8],
    k: usize,
    contig: u32,
    p1: u32,
    p2: u32,
    ref_seq: &[u8],
) -> SpannedOutcome {
    let Ok(k_i) = i128::try_from(k) else {
        return SpannedOutcome::Unsupported;
    };
    let Ok(l_i) = i128::try_from(w.len()) else {
        return SpannedOutcome::Unsupported;
    };
    let p1_i = i128::from(p1);
    let p2_i = i128::from(p2);
    let o = 0i128.max(2 * k_i - l_i).max(p1_i + k_i - p2_i);

    let Ok(q_start) = usize::try_from(k_i - o) else {
        return SpannedOutcome::Unsupported;
    };
    let Ok(q_end) = usize::try_from(l_i - k_i) else {
        return SpannedOutcome::Unsupported;
    };
    let Ok(r_start) = usize::try_from(p1_i + k_i - o) else {
        return SpannedOutcome::Unsupported;
    };
    let Ok(r_end) = usize::try_from(p2) else {
        return SpannedOutcome::Unsupported;
    };

    let (Some(q), Some(r)) = (w.get(q_start..q_end), ref_seq.get(r_start..r_end)) else {
        return SpannedOutcome::Unsupported;
    };
    if q.len() != r.len() {
        let abs_diff = q.len().abs_diff(r.len());
        if abs_diff >= 50 || q.len().max(r.len()) > 5000 {
            let Ok(length) = u64::try_from(abs_diff) else {
                return SpannedOutcome::Unsupported;
            };
            let kind = if r.len() > q.len() {
                SignalKind::Del
            } else {
                SignalKind::Ins
            };
            return SpannedOutcome::Signal(Signal {
                kind,
                left_contig: contig,
                left_pos: p1,
                left_reverse: false,
                right_contig: contig,
                right_pos: p2,
                right_reverse: false,
                length,
            });
        }
        return indel_event(contig, ref_seq, r_start, r_end, q_start, q, r);
    }

    let mut events = Vec::new();
    for (i, (&qb, &rb)) in q.iter().zip(r.iter()).enumerate() {
        if qb != rb {
            let Some(pos) = r_start.checked_add(i) else {
                return SpannedOutcome::Unsupported;
            };
            let Ok(pos) = u32::try_from(pos) else {
                return SpannedOutcome::Unsupported;
            };
            let Some(lo) = q_start.checked_add(i) else {
                return SpannedOutcome::Unsupported;
            };
            let Some(hi) = lo.checked_add(1) else {
                return SpannedOutcome::Unsupported;
            };
            let event = Event {
                contig,
                pos,
                reference: vec![rb],
                alt: vec![qb],
            };
            events.push((event, SampleSpan { lo, hi }));
        }
    }
    SpannedOutcome::Events(events)
}

fn flank_signal(kind: SignalKind, left: Anchor, right: Anchor) -> SpannedOutcome {
    SpannedOutcome::Signal(Signal {
        kind,
        left_contig: left.contig,
        left_pos: left.pos,
        left_reverse: left.reverse,
        right_contig: right.contig,
        right_pos: right.pos,
        right_reverse: right.reverse,
        length: 0,
    })
}

fn to_sample_span(
    a: usize,
    window_len: usize,
    reverse: bool,
    span: SampleSpan,
) -> Option<SampleSpan> {
    let (lo, hi) = if reverse {
        let end = a.checked_add(window_len)?;
        (end.checked_sub(span.hi)?, end.checked_sub(span.lo)?)
    } else {
        (a.checked_add(span.lo)?, a.checked_add(span.hi)?)
    };
    Some(SampleSpan { lo, hi })
}

/// Events and sample spans of one run of `seq` (a sample contig).
pub fn extract_spanned_events<K: KmerBits, A: AnchorSource<K> + ?Sized>(
    seq: &[u8],
    run: &Run,
    k: usize,
    reference: &Reference,
    positions: &A,
) -> SpannedOutcome {
    let Some((a, left)) = place_flank(seq, run.left_flank(), true, k, positions) else {
        return SpannedOutcome::Unplaced;
    };
    let Some((b, right)) = place_flank(seq, run.right_flank(), false, k, positions) else {
        return SpannedOutcome::Unplaced;
    };

    if left.contig != right.contig {
        return flank_signal(SignalKind::Bnd, left, right);
    }
    if left.reverse != right.reverse {
        return flank_signal(SignalKind::Inv, left, right);
    }

    let (p1, p2) = if left.reverse {
        (right.pos, left.pos)
    } else {
        (left.pos, right.pos)
    };
    if p2 <= p1 {
        return flank_signal(SignalKind::Bnd, left, right);
    }

    let Some(ref_contig) = usize::try_from(left.contig)
        .ok()
        .and_then(|idx| reference.contigs().get(idx))
    else {
        return SpannedOutcome::Unsupported;
    };

    if b < a {
        return SpannedOutcome::Unsupported;
    }
    let Some(w_end) = b.checked_add(k) else {
        return SpannedOutcome::Unsupported;
    };
    let Some(raw_w) = seq.get(a..w_end) else {
        return SpannedOutcome::Unsupported;
    };
    let Some(w) = oriented_window(raw_w, left.reverse) else {
        return SpannedOutcome::Unsupported;
    };

    match substitution_events(&w, k, left.contig, p1, p2, &ref_contig.seq) {
        SpannedOutcome::Events(events) => {
            let mut mapped = Vec::with_capacity(events.len());
            for (ev, span) in events {
                let Some(sample_span) = to_sample_span(a, raw_w.len(), left.reverse, span) else {
                    return SpannedOutcome::Unsupported;
                };
                mapped.push((ev, sample_span));
            }
            SpannedOutcome::Events(mapped)
        }
        other => other,
    }
}

/// Events of one run of `seq` (a sample contig).
pub fn extract_events<K: KmerBits, A: AnchorSource<K> + ?Sized>(
    seq: &[u8],
    run: &Run,
    k: usize,
    reference: &Reference,
    positions: &A,
) -> RunOutcome {
    match extract_spanned_events(seq, run, k, reference, positions) {
        SpannedOutcome::Events(events) => {
            RunOutcome::Events(events.into_iter().map(|(e, _)| e).collect())
        }
        SpannedOutcome::Signal(s) => RunOutcome::Signal(s),
        SpannedOutcome::Unplaced => RunOutcome::Unplaced,
        SpannedOutcome::Unsupported => RunOutcome::Unsupported,
    }
}

/// Everything a sample is compared with.
#[derive(Debug, Clone, Copy)]
pub struct CallContext<'a, K> {
    /// Reference contigs.
    pub reference: &'a Reference,
    /// Reference k-mer set (same k and strand).
    pub refset: &'a RefSet<K>,
    /// Unique reference k-mer positions (same k and strand).
    pub positions: &'a dyn AnchorSource<K>,
    /// Exclusive k-mers, sorted (canonical values in canonical mode).
    pub exclusive: &'a [K],
    /// k-mer size.
    pub k: usize,
    /// Strand mode.
    pub strand: Strand,
}

/// Counters over runs.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, PartialOrd, Ord)]
pub struct CallStats {
    /// Kept runs (informative or not).
    pub runs: u64,
    /// Kept runs holding an exclusive k-mer.
    pub informative_runs: u64,
    /// Runs discarded because they touch a contig end.
    pub runs_discarded_edge: u64,
    /// Runs discarded because they are next to an ambiguous window.
    pub runs_discarded_ambiguous: u64,
    /// Informative runs whose flanks could not be placed.
    pub unplaced: u64,
    /// Informative runs that gave a structural signal.
    pub signals: u64,
    /// Informative runs that gave `RunOutcome::Unsupported`.
    pub unsupported: u64,
    /// Events of informative runs dropped because no exclusive k-mer of the sample covers them.
    pub uncovered_events: u64,
}

/// Status of a structural record.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum SignalStatus {
    /// Both flanks placed; `signal` is set.
    Placed,
    /// A flank could not be placed; `signal` is `None`.
    Unplaced,
}

/// A structural record of one sample.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct SampleSignal {
    /// Index of the sample in `Calls::sample_names`.
    pub sample: u32,
    /// Index of the contig (record) inside the sample.
    pub sample_contig: u32,
    /// Start of the run in that contig.
    pub run_start: u64,
    /// Placed or unplaced.
    pub status: SignalStatus,
    /// The signal when placed.
    pub signal: Option<Signal>,
}

/// Result for one sample before aggregation.
#[derive(Debug, Clone, Default, PartialEq, Eq, PartialOrd, Ord)]
pub struct SampleCalls<K> {
    /// Events of informative runs with the exclusive k-mers of this sample that cover them
    /// (sorted, deduplicated); an empty list means none covers the event.
    pub events: Vec<(Event, Vec<K>)>,
    /// Events of non-informative runs (sorted, deduplicated). They only add carriers to
    /// events that some sample covers with an exclusive k-mer of its own.
    pub passive: Vec<Event>,
    /// Structural records (field `sample` is 0 here; set by `aggregate`).
    pub signals: Vec<SampleSignal>,
    /// Counters.
    pub stats: CallStats,
}

/// Variant type of an event.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum EventKind {
    /// Reference and alternative of equal length.
    Snp,
    /// Alternative longer than the reference.
    Ins,
    /// Reference longer than the alternative.
    Del,
}

/// An event with the samples carrying it.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct CalledEvent {
    /// The event.
    pub event: Event,
    /// Its type.
    pub kind: EventKind,
    /// Indices (into Calls::sample_names) of the carrying samples, ascending: those with an
    /// exclusive k-mer of their own covering the event and those in `aligned`.
    pub samples: Vec<u32>,
    /// Indices of the carrying samples that have no exclusive k-mer of their own covering
    /// the event, found in the alignment of one of their runs (a subset of `samples`),
    /// ascending.
    pub aligned: Vec<u32>,
    /// Distinct exclusive k-mers supporting it, over all carrying samples.
    pub n_kmers: u64,
}

/// An event found in informative runs but covered by an exclusive k-mer in no sample.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct UncoveredEvent {
    /// The event.
    pub event: Event,
    /// Its type.
    pub kind: EventKind,
    /// Indices (into `Calls::sample_names`) of the samples showing it in an informative run,
    /// ascending.
    pub samples: Vec<u32>,
}

/// Calls of one class.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Calls {
    /// Events sorted by `event`.
    pub events: Vec<CalledEvent>,
    /// Events covered by an exclusive k-mer in no sample, sorted by `event`; not called.
    pub uncovered: Vec<UncoveredEvent>,
    /// Structural records sorted (derived order).
    pub signals: Vec<SampleSignal>,
    /// Sample names in sample-index order (sorted, see `aggregate`).
    pub sample_names: Vec<String>,
    /// Number of samples (`AN`).
    pub n_samples: u32,
    /// Counters summed over samples.
    pub stats: CallStats,
}

fn covering_kmers<K: KmerBits>(
    contig: &[u8],
    span: SampleSpan,
    k: usize,
    canonical: bool,
    exclusive: &[K],
) -> Vec<K> {
    if k == 0 || span.hi == 0 {
        return Vec::new();
    }
    let s_min = span.lo.saturating_sub(k - 1);
    let last_start = span.hi - 1;
    let s_end = last_start.saturating_add(k).min(contig.len());
    if s_end < s_min.saturating_add(k) {
        return Vec::new();
    }
    let Some(slice) = contig.get(s_min..s_end) else {
        return Vec::new();
    };
    let mut kmers: Vec<K> = KmerIter::<K>::new(slice, k, canonical)
        .map(|(_, x)| x)
        .filter(|x| exclusive.binary_search(x).is_ok())
        .collect();
    kmers.sort_unstable();
    kmers.dedup();
    kmers
}

/// Calls one sample given as its contigs.
pub fn call_sample<K: KmerBits>(ctx: &CallContext<'_, K>, contigs: &[&[u8]]) -> SampleCalls<K> {
    let mut out = SampleCalls {
        events: Vec::new(),
        passive: Vec::new(),
        signals: Vec::new(),
        stats: CallStats::default(),
    };
    let canonical = ctx.strand == Strand::Canonical;

    for (c, &contig) in contigs.iter().enumerate() {
        let scan = find_runs(contig, ctx.k, ctx.strand, ctx.refset, ctx.exclusive);
        let n_runs = u64::try_from(scan.runs.len()).unwrap_or(u64::MAX);
        out.stats.runs = out.stats.runs.saturating_add(n_runs);
        out.stats.runs_discarded_edge = out
            .stats
            .runs_discarded_edge
            .saturating_add(scan.runs_discarded_edge);
        out.stats.runs_discarded_ambiguous = out
            .stats
            .runs_discarded_ambiguous
            .saturating_add(scan.runs_discarded_ambiguous);

        let sample_contig = u32::try_from(c).unwrap_or(u32::MAX);
        for run in &scan.runs {
            if !run.informative {
                if let SpannedOutcome::Events(events) =
                    extract_spanned_events(contig, run, ctx.k, ctx.reference, ctx.positions)
                {
                    for (event, _) in events {
                        out.passive.push(event);
                    }
                }
                continue;
            }
            out.stats.informative_runs = out.stats.informative_runs.saturating_add(1);
            let run_start = u64::try_from(run.start).unwrap_or(u64::MAX);
            match extract_spanned_events(contig, run, ctx.k, ctx.reference, ctx.positions) {
                SpannedOutcome::Events(events) => {
                    for (event, span) in events {
                        let kmers = covering_kmers(contig, span, ctx.k, canonical, ctx.exclusive);
                        if kmers.is_empty() {
                            out.stats.uncovered_events =
                                out.stats.uncovered_events.saturating_add(1);
                        }
                        out.events.push((event, kmers));
                    }
                }
                SpannedOutcome::Signal(signal) => {
                    out.stats.signals = out.stats.signals.saturating_add(1);
                    out.signals.push(SampleSignal {
                        sample: 0,
                        sample_contig,
                        run_start,
                        status: SignalStatus::Placed,
                        signal: Some(signal),
                    });
                }
                SpannedOutcome::Unplaced => {
                    out.stats.unplaced = out.stats.unplaced.saturating_add(1);
                    out.signals.push(SampleSignal {
                        sample: 0,
                        sample_contig,
                        run_start,
                        status: SignalStatus::Unplaced,
                        signal: None,
                    });
                }
                SpannedOutcome::Unsupported => {
                    out.stats.unsupported = out.stats.unsupported.saturating_add(1);
                }
            }
        }
    }

    out.passive.sort_unstable();
    out.passive.dedup();
    out
}

fn event_kind(event: &Event) -> EventKind {
    match event.reference.len().cmp(&event.alt.len()) {
        std::cmp::Ordering::Equal => EventKind::Snp,
        std::cmp::Ordering::Less => EventKind::Ins,
        std::cmp::Ordering::Greater => EventKind::Del,
    }
}

fn add_stats(total: &mut CallStats, part: &CallStats) {
    total.runs = total.runs.saturating_add(part.runs);
    total.informative_runs = total.informative_runs.saturating_add(part.informative_runs);
    total.runs_discarded_edge = total
        .runs_discarded_edge
        .saturating_add(part.runs_discarded_edge);
    total.runs_discarded_ambiguous = total
        .runs_discarded_ambiguous
        .saturating_add(part.runs_discarded_ambiguous);
    total.unplaced = total.unplaced.saturating_add(part.unplaced);
    total.signals = total.signals.saturating_add(part.signals);
    total.unsupported = total.unsupported.saturating_add(part.unsupported);
    total.uncovered_events = total.uncovered_events.saturating_add(part.uncovered_events);
}

struct EventEntry<K> {
    covered: Vec<u32>,
    kmers: Vec<K>,
    uncovered: Vec<u32>,
    passive: Vec<u32>,
}

impl<K> Default for EventEntry<K> {
    fn default() -> Self {
        Self {
            covered: Vec::new(),
            kmers: Vec::new(),
            uncovered: Vec::new(),
            passive: Vec::new(),
        }
    }
}

/// Builds `Calls` from per-sample results added in any order (see `aggregate`).
pub struct Aggregator<K> {
    sample_names: Vec<String>,
    events: BTreeMap<Event, EventEntry<K>>,
    signals: Vec<SampleSignal>,
    stats: CallStats,
}

impl<K: KmerBits> Aggregator<K> {
    /// `sample_names[i]` is the name of the sample with index `i`.
    pub fn new(sample_names: Vec<String>) -> Self {
        Self {
            sample_names,
            events: BTreeMap::new(),
            signals: Vec::new(),
            stats: CallStats::default(),
        }
    }

    /// Adds the calls of sample `idx` (each sample once, in any order).
    pub fn add(&mut self, idx: u32, calls: SampleCalls<K>) {
        add_stats(&mut self.stats, &calls.stats);
        for mut sig in calls.signals {
            sig.sample = idx;
            self.signals.push(sig);
        }
        for (event, kmers) in calls.events {
            let entry = self.events.entry(event).or_default();
            if kmers.is_empty() {
                entry.uncovered.push(idx);
            } else {
                entry.covered.push(idx);
                entry.kmers.extend(kmers);
            }
        }
        for event in calls.passive {
            self.events.entry(event).or_default().passive.push(idx);
        }
    }

    /// Sorts and deduplicates every event's k-mers and samples (bounds memory).
    pub fn compact(&mut self) {
        for entry in self.events.values_mut() {
            entry.covered.sort_unstable();
            entry.covered.dedup();
            entry.kmers.sort_unstable();
            entry.kmers.dedup();
            entry.uncovered.sort_unstable();
            entry.uncovered.dedup();
            entry.passive.sort_unstable();
            entry.passive.dedup();
        }
    }

    /// The aggregated calls.
    pub fn finish(mut self) -> Calls {
        self.compact();
        let mut events = Vec::new();
        let mut uncovered = Vec::new();
        for (event, entry) in self.events {
            let kind = event_kind(&event);
            if entry.covered.is_empty() {
                if !entry.uncovered.is_empty() {
                    uncovered.push(UncoveredEvent {
                        event,
                        kind,
                        samples: entry.uncovered,
                    });
                }
            } else {
                let mut aligned: Vec<u32> = entry
                    .uncovered
                    .into_iter()
                    .chain(entry.passive)
                    .filter(|s| entry.covered.binary_search(s).is_err())
                    .collect();
                aligned.sort_unstable();
                aligned.dedup();
                let mut samples = entry.covered;
                if !aligned.is_empty() {
                    samples.extend_from_slice(&aligned);
                    samples.sort_unstable();
                }
                let n_kmers = u64::try_from(entry.kmers.len()).unwrap_or(u64::MAX);
                events.push(CalledEvent {
                    event,
                    kind,
                    samples,
                    aligned,
                    n_kmers,
                });
            }
        }
        self.signals.sort();
        let n_samples = u32::try_from(self.sample_names.len()).unwrap_or(u32::MAX);
        Calls {
            events,
            uncovered,
            signals: self.signals,
            sample_names: self.sample_names,
            n_samples,
            stats: self.stats,
        }
    }
}

/// Aggregates per-sample results. Samples are ordered by `(name, SampleCalls)` (so the
/// input order does not matter) and numbered from 0 in that order.
pub fn aggregate<K: KmerBits>(mut samples: Vec<(String, SampleCalls<K>)>) -> Calls {
    samples.sort();
    let names = samples.iter().map(|(name, _)| name.clone()).collect();
    let mut agg = Aggregator::new(names);
    for (idx, (_, sc)) in samples.into_iter().enumerate() {
        agg.add(u32::try_from(idx).unwrap_or(u32::MAX), sc);
    }
    agg.finish()
}

/// Samples called in parallel before their results are merged.
pub const CALL_CHUNK: usize = 1024;

fn call_class_chunked<K: KmerBits + Send + Sync>(
    ctx: &CallContext<'_, K>,
    samples: &[(String, Vec<Vec<u8>>)],
    chunk: usize,
) -> Calls {
    let mut order: Vec<usize> = (0..samples.len()).collect();
    order.sort_by(|&a, &b| samples[a].cmp(&samples[b]));
    let names = order.iter().map(|&i| samples[i].0.clone()).collect();
    let mut agg = Aggregator::new(names);
    let step = chunk.max(1);
    for (chunk_idx, chunk_order) in order.chunks(step).enumerate() {
        let base = chunk_idx * step;
        let part: Vec<(u32, SampleCalls<K>)> = chunk_order
            .par_iter()
            .enumerate()
            .map(|(offset, &i)| {
                let r = u32::try_from(base + offset).unwrap_or(u32::MAX);
                let slices: Vec<&[u8]> = samples[i].1.iter().map(Vec::as_slice).collect();
                (r, call_sample(ctx, &slices))
            })
            .collect();
        for (r, calls) in part {
            agg.add(r, calls);
        }
        agg.compact();
    }
    agg.finish()
}

/// Calls every sample (in parallel on the current rayon pool) and aggregates them.
/// Each sample is `(name, contigs)`. Samples are numbered by `(name, contigs)`, so the
/// input order does not matter; at most `CALL_CHUNK` samples' calls are held at once.
pub fn call_class<K: KmerBits + Send + Sync>(
    ctx: &CallContext<'_, K>,
    samples: &[(String, Vec<Vec<u8>>)],
) -> Calls {
    call_class_chunked(ctx, samples, CALL_CHUNK)
}

fn window_kmer<K: KmerBits>(seq: &[u8], start: usize, k: usize) -> Option<K> {
    let end = start.checked_add(k)?;
    let window = seq.get(start..end)?;
    K::pack(window)
}

fn collect_walk<K: KmerBits>(
    contig: &[u8],
    flank_start: usize,
    step_left: bool,
    k: usize,
    index: &OnDemand<K>,
    out: &mut Vec<K>,
) {
    let anchored = solid_anchor(contig, flank_start, step_left, k, index);
    if anchored.is_some() {
        return;
    }
    let max_step = MAX_WALK + ANCHOR_SPAN - 1;
    for step in 1..=max_step {
        let Some(w) = (if step_left {
            flank_start.checked_sub(step)
        } else {
            flank_start.checked_add(step)
        }) else {
            break;
        };
        if let Some(kmer) = window_kmer::<K>(contig, w, k) {
            out.push(kmer);
        }
    }
}

/// One sample: its name and its contigs.
pub type Sample = (String, Vec<Vec<u8>>);

/// Samples that can be read several times, in chunks, always in the same order.
pub trait SampleSource {
    /// Calls `f` with consecutive chunks of at most `chunk` samples (`chunk >= 1`),
    /// in the same order on every call, stopping at the first error.
    fn for_each_chunk(
        &self,
        chunk: usize,
        f: &mut dyn FnMut(&[Sample]) -> Result<(), GramepError>,
    ) -> Result<(), GramepError>;
}

impl SampleSource for [Sample] {
    fn for_each_chunk(
        &self,
        chunk: usize,
        f: &mut dyn FnMut(&[Sample]) -> Result<(), GramepError>,
    ) -> Result<(), GramepError> {
        for part in self.chunks(chunk.max(1)) {
            f(part)?;
        }
        Ok(())
    }
}

impl SampleSource for Vec<Sample> {
    fn for_each_chunk(
        &self,
        chunk: usize,
        f: &mut dyn FnMut(&[Sample]) -> Result<(), GramepError>,
    ) -> Result<(), GramepError> {
        self.as_slice().for_each_chunk(chunk, f)
    }
}

type OrderKey = (String, [u8; 32]);

struct Pass1Sample<K> {
    key: OrderKey,
    kmers: Vec<K>,
}

fn sample_digest(contigs: &[Vec<u8>]) -> [u8; 32] {
    let mut hasher = Sha256::new();
    for contig in contigs {
        let len = u64::try_from(contig.len()).unwrap_or(u64::MAX);
        hasher.update(len.to_le_bytes());
        hasher.update(contig);
    }
    hasher.finalize().into()
}

fn checked_slice_end(base: usize, batch_len: usize, total: usize) -> Result<usize, GramepError> {
    base.checked_add(batch_len)
        .filter(|&end| end <= total)
        .ok_or_else(|| GramepError::Internal("samples changed between passes".into()))
}

fn pass1_sample<K: KmerBits>(
    name: &str,
    contigs: &[Vec<u8>],
    k: usize,
    strand: Strand,
    refset: &RefSet<K>,
    exclusive: &[K],
    with_gaps: bool,
) -> Pass1Sample<K> {
    let mut kmers = Vec::new();
    for contig in contigs {
        let runs = find_runs(contig, k, strand, refset, exclusive).runs;
        for run in &runs {
            let left = run.left_flank();
            let right = run.right_flank();
            for j in 0..ANCHOR_SPAN {
                if let Some(w) = left.checked_sub(j) {
                    kmers.extend(window_kmer::<K>(contig, w, k));
                }
                if let Some(w) = right.checked_add(j) {
                    kmers.extend(window_kmer::<K>(contig, w, k));
                }
            }
        }
        if with_gaps {
            callable::gap_span_kmers::<K>(contig, k, &mut kmers);
        }
    }
    Pass1Sample {
        key: (name.to_string(), sample_digest(contigs)),
        kmers,
    }
}

type Pass3Hits = (Vec<(usize, u64)>, Vec<(usize, u128)>);

#[allow(clippy::too_many_arguments)]
fn pass3_sample<K: KmerBits>(
    contigs: &[Vec<u8>],
    k: usize,
    strand: Strand,
    reference: &Reference,
    refset: &RefSet<K>,
    exclusive: &[K],
    on_demand: &OnDemand<K>,
    blocked: &callable::BlockedIndex,
    candidates: &[(K, u64)],
    pool_kmers: &[K],
    cover: &callable::SlotCover,
    class_n: u64,
) -> Pass3Hits {
    let canonical = strand == Strand::Canonical;
    let ref_contigs = reference.contigs();
    let mut out = Vec::new();
    let mut masks = Vec::new();
    let mut kept: Vec<(usize, Option<usize>, Option<usize>)> = Vec::new();
    for contig in contigs {
        for run in find_runs(contig, k, strand, refset, exclusive).runs {
            let Some(win_end) = run
                .start
                .checked_add(run.len)
                .and_then(|v| v.checked_add(k))
                .and_then(|v| v.checked_sub(1))
            else {
                continue;
            };
            let Some(window_slice) = contig.get(run.start..win_end) else {
                continue;
            };
            kept.clear();
            for (offset, kmer) in KmerIter::<K>::new(window_slice, k, canonical) {
                let cand_idx = candidates.binary_search_by_key(&kmer, |&(ck, _)| ck).ok();
                let pool_idx = pool_kmers.binary_search(&kmer).ok();
                if cand_idx.is_some() || pool_idx.is_some() {
                    if let Some(x) = run.start.checked_add(offset) {
                        kept.push((x, cand_idx, pool_idx));
                    }
                }
            }
            if kept.is_empty() {
                continue;
            }
            let mut placed = place_flank(contig, run.left_flank(), true, k, on_demand);
            if placed.is_none() {
                placed = place_flank(contig, run.right_flank(), false, k, on_demand);
            }
            let Some((w, anchor)) = placed else {
                continue;
            };
            let ref_contig = usize::try_from(anchor.contig)
                .ok()
                .and_then(|ci| ref_contigs.get(ci));
            let Some(ref_contig) = ref_contig else {
                continue;
            };
            let contig_len = ref_contig.seq.len();
            for &(x, cand_idx, pool_idx) in &kept {
                let Some(x_end) = x.checked_add(k) else {
                    continue;
                };
                let mapped = callable::map_interval(w, anchor, k, x, x_end, contig_len);
                if let Some((c, s, e)) = mapped {
                    if let Some(idx) = cand_idx {
                        let m = class_n.saturating_sub(blocked.count(c, s, e));
                        out.push((idx, m));
                    }
                    if let Some(pidx) = pool_idx {
                        let mask = cover.mask(c, s, e);
                        if mask != 0 {
                            masks.push((pidx, mask));
                        }
                    }
                }
            }
        }
    }
    (out, masks)
}

struct Chunked<K> {
    calls: Option<Calls>,
    rescue: Rescue<K>,
}

#[allow(clippy::too_many_arguments)]
fn on_demand_chunked<K: KmerBits + Send + Sync, S: SampleSource + ?Sized>(
    reference: &Reference,
    refset: &RefSet<K>,
    exclusive: &[K],
    k: usize,
    strand: Strand,
    samples: &S,
    rule: Option<CallableRule<'_, K>>,
    call: bool,
    chunk: usize,
) -> Result<Chunked<K>, GramepError> {
    let mut pool_lookup: Vec<(u64, usize)> = Vec::new();
    let mut pool_gaps: Vec<Vec<(u32, u32, u32)>> = Vec::new();
    if let Some(ref rule) = rule {
        if rule.pool_positions.len() > 128 {
            return Err(GramepError::Internal(
                "stability pool has more than 128 samples".into(),
            ));
        }
        if !rule.pool_positions.is_empty() {
            pool_lookup = rule
                .pool_positions
                .iter()
                .enumerate()
                .map(|(p, &pos)| (pos, p))
                .collect();
            pool_lookup.sort_unstable();
            pool_gaps = vec![Vec::new(); rule.pool_positions.len()];
        }
    }

    let step = chunk.max(1);
    let with_gaps = rule.is_some();
    let mut keys: Vec<OrderKey> = Vec::new();
    let mut wanted: Vec<K> = Vec::new();
    samples.for_each_chunk(step, &mut |batch| {
        let part: Vec<Pass1Sample<K>> = batch
            .par_iter()
            .map(|(name, contigs)| {
                pass1_sample(name, contigs, k, strand, refset, exclusive, with_gaps)
            })
            .collect();
        for item in part {
            keys.push(item.key);
            wanted.extend(item.kmers);
        }
        wanted.sort_unstable();
        wanted.dedup();
        Ok(())
    })?;

    let mut on_demand = OnDemand::build(reference, k, strand, &wanted)?;

    let n = keys.len();
    let mut extra: Vec<K> = Vec::new();
    let mut blocked = if with_gaps {
        callable::BlockedIndex::new(reference.contigs().len(), k)
    } else {
        callable::BlockedIndex::default()
    };
    let mut base = 0usize;
    samples.for_each_chunk(step, &mut |batch| {
        let end = checked_slice_end(base, batch.len(), n)?;
        let part: Vec<_> = batch
            .par_iter()
            .enumerate()
            .map(|(i, (_, contigs))| {
                let mut walk = Vec::new();
                let mut gaps = Vec::new();
                for contig in contigs {
                    for run in find_runs(contig, k, strand, refset, exclusive).runs {
                        collect_walk(contig, run.left_flank(), true, k, &on_demand, &mut walk);
                        collect_walk(contig, run.right_flank(), false, k, &on_demand, &mut walk);
                    }
                    if with_gaps {
                        gaps.extend(callable::place_gaps(contig, k, reference, &on_demand));
                    }
                }
                if with_gaps {
                    callable::merge_for_windows(&mut gaps, k);
                }
                (base.saturating_add(i), walk, gaps)
            })
            .collect();
        for (idx, walk, gaps) in part {
            extra.extend(walk);
            if with_gaps {
                blocked.add_sample(&gaps);
                if !pool_lookup.is_empty() && !gaps.is_empty() {
                    let pos = u64::try_from(idx).unwrap_or(u64::MAX);
                    if let Ok(found) = pool_lookup.binary_search_by_key(&pos, |&(x, _)| x) {
                        if let Some(&(_, p)) = pool_lookup.get(found) {
                            if let Some(slot) = pool_gaps.get_mut(p) {
                                *slot = gaps;
                            }
                        }
                    }
                }
            }
        }
        extra.sort_unstable();
        extra.dedup();
        base = end;
        Ok(())
    })?;
    if base != n {
        return Err(GramepError::Internal(
            "samples changed between passes".into(),
        ));
    }
    if with_gaps {
        blocked.finish();
    }

    if !extra.is_empty() {
        wanted.extend(extra);
        on_demand = OnDemand::build(reference, k, strand, &wanted)?;
    }
    drop(wanted);

    let mut rescued: Vec<(K, u64)> = Vec::new();
    let mut max_ambiguous = 0u64;
    let mut masks: Vec<(K, u128)> = Vec::new();
    if let Some(rule) = rule {
        let cover =
            callable::SlotCover::new(reference.contigs().len(), &pool_gaps).ok_or_else(|| {
                GramepError::Internal("stability pool has more than 128 samples".into())
            })?;
        drop(pool_gaps);
        let want_masks = !rule.pool_kmers.is_empty() && !cover.is_empty();
        let t = rule.threshold;
        let class_n = rule.n_samples;
        max_ambiguous = blocked.max_window_count();
        let candidates = if class_n > 0 && t > 0 && max_ambiguous > 0 {
            let m_min = class_n.saturating_sub(max_ambiguous);
            let num = u128::from(t) * u128::from(m_min) + u128::from(class_n) - 1;
            let raw = num / u128::from(class_n);
            let min_count = u64::try_from(raw).unwrap_or(u64::MAX).max(1);
            if min_count < t {
                (rule.candidates)(min_count)?
            } else {
                Vec::new()
            }
        } else {
            Vec::new()
        };
        let pool_kmers: &[K] = if want_masks { rule.pool_kmers } else { &[] };
        if !candidates.is_empty() || want_masks {
            let mut min_m = vec![u64::MAX; candidates.len()];
            let mut raw_masks: Vec<(usize, u128)> = Vec::new();
            let mut base = 0usize;
            samples.for_each_chunk(step, &mut |batch| {
                let end = checked_slice_end(base, batch.len(), n)?;
                let part: Vec<Pass3Hits> = batch
                    .par_iter()
                    .map(|(_, contigs)| {
                        pass3_sample(
                            contigs,
                            k,
                            strand,
                            reference,
                            refset,
                            exclusive,
                            &on_demand,
                            &blocked,
                            &candidates,
                            pool_kmers,
                            &cover,
                            class_n,
                        )
                    })
                    .collect();
                for (cand_hits, mask_hits) in part {
                    for (idx, m) in cand_hits {
                        if let Some(slot) = min_m.get_mut(idx) {
                            *slot = (*slot).min(m);
                        }
                    }
                    raw_masks.extend(mask_hits);
                }
                if want_masks {
                    raw_masks.sort_unstable();
                    raw_masks.dedup();
                }
                base = end;
                Ok(())
            })?;
            if base != n {
                return Err(GramepError::Internal(
                    "samples changed between passes".into(),
                ));
            }
            for (&(kmer, c), &m) in candidates.iter().zip(&min_m) {
                if m != u64::MAX
                    && u128::from(c) * u128::from(class_n) >= u128::from(t) * u128::from(m)
                {
                    rescued.push((kmer, c));
                }
            }
            if want_masks && !raw_masks.is_empty() {
                masks.reserve(raw_masks.len());
                for (pool_idx, mask) in raw_masks {
                    if let Some(&kmer) = pool_kmers.get(pool_idx) {
                        masks.push((kmer, mask));
                    }
                }
                masks.sort_unstable();
                masks.dedup();
            }
        }
    }
    drop(blocked);

    let n_stored = on_demand.n_stored();
    let calls = if call {
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by(|&a, &b| keys[a].cmp(&keys[b]));
        let mut rank = vec![0usize; n];
        for (r, &i) in order.iter().enumerate() {
            rank[i] = r;
        }
        let names: Vec<String> = order.iter().map(|&i| keys[i].0.clone()).collect();
        drop(order);
        drop(keys);

        let merged_exclusive: Vec<K> = if rescued.is_empty() {
            Vec::new()
        } else {
            let mut merged = Vec::with_capacity(exclusive.len().saturating_add(rescued.len()));
            merged.extend_from_slice(exclusive);
            merged.extend(rescued.iter().map(|&(kmer, _)| kmer));
            merged.sort_unstable();
            merged.dedup();
            merged
        };
        let call_exclusive: &[K] = if rescued.is_empty() {
            exclusive
        } else {
            &merged_exclusive
        };

        let ctx = CallContext {
            reference,
            refset,
            positions: &on_demand,
            exclusive: call_exclusive,
            k,
            strand,
        };
        let mut agg = Aggregator::new(names);
        let mut base = 0usize;
        samples.for_each_chunk(step, &mut |batch| {
            let end = checked_slice_end(base, batch.len(), n)?;
            let part: Vec<(u32, SampleCalls<K>)> = batch
                .par_iter()
                .zip(rank[base..end].par_iter())
                .map(|((_, contigs), &r)| {
                    let slices: Vec<&[u8]> = contigs.iter().map(Vec::as_slice).collect();
                    (
                        u32::try_from(r).unwrap_or(u32::MAX),
                        call_sample(&ctx, &slices),
                    )
                })
                .collect();
            for (r, calls) in part {
                agg.add(r, calls);
            }
            agg.compact();
            base = end;
            Ok(())
        })?;
        if base != n {
            return Err(GramepError::Internal(
                "samples changed between passes".into(),
            ));
        }
        Some(agg.finish())
    } else {
        drop(keys);
        None
    };

    Ok(Chunked {
        calls,
        rescue: Rescue {
            n_stored,
            rescued,
            max_ambiguous,
            masks,
        },
    })
}

/// Inputs of the callable-sample rule of `call_class_rescued`.
pub struct CallableRule<'a, K> {
    /// Prevalence threshold `T` of the class.
    pub threshold: u64,
    /// Number of samples `n` of the class (the prevalence denominator).
    pub n_samples: u64,
    /// Called once with `min_count`; returns the k-mers absent from the reference whose
    /// prevalence lies in `[min_count, threshold)`, with that prevalence, sorted by k-mer
    /// without duplicates (canonical values in canonical mode, like `exclusive`).
    pub candidates: &'a mut dyn FnMut(u64) -> Result<Vec<(K, u64)>, GramepError>,
    /// Reading positions (0-based, the order of `samples`) of the stability pool's samples, in
    /// slot order (`StabilityPool::positions`); at most 128. Empty: no stability masks.
    pub pool_positions: &'a [u64],
    /// The pooled samples' k-mers absent from the reference, sorted
    /// (`StabilityPool::absent_kmers`). Empty: no stability masks.
    pub pool_kmers: &'a [K],
}

/// Result of `call_class_rescued`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RescuedCalls<K> {
    /// The calls, made with the exclusive k-mers plus `rescued`.
    pub calls: Calls,
    /// `n_stored()` of the anchor index used for calling.
    pub n_stored: usize,
    /// K-mers made exclusive by the callable-sample rule, with their prevalence, sorted.
    pub rescued: Vec<(K, u64)>,
    /// Largest number of samples with an ambiguous byte placed in one reference window of
    /// length `k` (`BlockedIndex::max_window_count`).
    pub max_ambiguous: u64,
    /// Stability masks: see `CallableRule::pool_positions`; `(kmer, mask)` sorted, without
    /// duplicates.
    pub masks: Vec<(K, u128)>,
}

/// Result of `rescue_class`: `RescuedCalls` without the calls.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Rescue<K> {
    /// `n_stored()` of the anchor index used for calling.
    pub n_stored: usize,
    /// K-mers made exclusive by the callable-sample rule, with their prevalence, sorted.
    pub rescued: Vec<(K, u64)>,
    /// Largest number of samples with an ambiguous byte placed in one reference window of
    /// length `k` (`BlockedIndex::max_window_count`).
    pub max_ambiguous: u64,
    /// Stability masks: see `CallableRule::pool_positions`; `(kmer, mask)` sorted, without
    /// duplicates.
    pub masks: Vec<(K, u128)>,
}

/// Calls a class with `OnDemand` anchors: pass 1 collects the flank span k-mers (`K::pack`
/// of windows `run.left_flank() - j` and `run.right_flank() + j` for `j in 0..ANCHOR_SPAN`)
/// of every run of every sample; pass 2 recomputes the runs and adds, for each run whose
/// left (right) flank has no solid anchor (no `ANCHOR_SPAN` collinear anchors) in the first
/// index, the windows `left_flank - 1 ..= left_flank - (MAX_WALK + ANCHOR_SPAN - 1)`
/// (`right_flank + 1 ..= right_flank + (MAX_WALK + ANCHOR_SPAN - 1)`) that exist in the
/// contig; the index is rebuilt with both sets when pass 2 added any. Samples are read
/// three times, `CALL_CHUNK` at a time, and numbered by name (ties broken by a SHA-256 of
/// the sequence). Returns the calls and `n_stored()` of the index used.
/// `call_class_rescued` runs the same passes with the callable-sample rule.
pub fn call_class_on_demand<K: KmerBits + Send + Sync, S: SampleSource + ?Sized>(
    reference: &Reference,
    refset: &RefSet<K>,
    exclusive: &[K],
    k: usize,
    strand: Strand,
    samples: &S,
) -> Result<(Calls, usize), GramepError> {
    if k < 3 || k > K::MAX_K {
        return Err(GramepError::InvalidK { k });
    }
    let res = on_demand_chunked(
        reference, refset, exclusive, k, strand, samples, None, true, CALL_CHUNK,
    )?;
    let calls = res
        .calls
        .ok_or_else(|| GramepError::Internal("calls missing".into()))?;
    Ok((calls, res.rescue.n_stored))
}

/// Like `call_class_on_demand`, then applies the callable-sample rule: a k-mer `X` absent
/// from the reference with prevalence `c(X) < T` is rescued when
/// `c(X) * n >= T * m(X)`, where `T` is `rule.threshold`, `n` is `rule.n_samples`, and
/// `m(X) = n - count` is the number of samples with no ambiguous byte placed inside the
/// reference window of `X` (`BlockedIndex::count`). When several occurrences of `X` give
/// different reference windows, the smallest `m` is used.
///
/// Pass 1 also collects `callable::gap_span_kmers` for every contig. Pass 2 also places
/// each sample's ambiguous gaps with the first `OnDemand` index (`callable::place_gaps`
/// and `callable::merge_for_windows`) into a `BlockedIndex`. After pass 2 rebuilds the
/// index, when `n > 0`, `T > 0`, `max_ambiguous > 0`, and
/// `min_count = max(1, ceil(T * (n - max_ambiguous) / n)) < T`, `rule.candidates` is called
/// with `min_count`. If it returns candidates, a third pass reads the samples again, maps
/// candidate windows in each run (`find_runs`) whose left or right flank is placed by
/// `place_flank` using the rebuilt index, and records the smallest `m` per candidate. A
/// k-mer is rescued only when at least one of its occurrences lies in a run whose left or
/// right flank is placed. Calling then uses `exclusive` merged with the rescued k-mers.
/// When `rule.pool_positions` and `rule.pool_kmers` are not empty and a pooled sample has a
/// placed ambiguous interval, the third pass also runs and records `masks`.
pub fn call_class_rescued<K: KmerBits + Send + Sync, S: SampleSource + ?Sized>(
    reference: &Reference,
    refset: &RefSet<K>,
    exclusive: &[K],
    k: usize,
    strand: Strand,
    samples: &S,
    rule: CallableRule<'_, K>,
) -> Result<RescuedCalls<K>, GramepError> {
    if k < 3 || k > K::MAX_K {
        return Err(GramepError::InvalidK { k });
    }
    let res = on_demand_chunked(
        reference,
        refset,
        exclusive,
        k,
        strand,
        samples,
        Some(rule),
        true,
        CALL_CHUNK,
    )?;
    let calls = res
        .calls
        .ok_or_else(|| GramepError::Internal("calls missing".into()))?;
    Ok(RescuedCalls {
        calls,
        n_stored: res.rescue.n_stored,
        rescued: res.rescue.rescued,
        max_ambiguous: res.rescue.max_ambiguous,
        masks: res.rescue.masks,
    })
}

/// Runs the passes of `call_class_rescued` and the callable-sample rule, without the final
/// calling pass.
pub fn rescue_class<K: KmerBits + Send + Sync, S: SampleSource + ?Sized>(
    reference: &Reference,
    refset: &RefSet<K>,
    exclusive: &[K],
    k: usize,
    strand: Strand,
    samples: &S,
    rule: CallableRule<'_, K>,
) -> Result<Rescue<K>, GramepError> {
    if k < 3 || k > K::MAX_K {
        return Err(GramepError::InvalidK { k });
    }
    let res = on_demand_chunked(
        reference,
        refset,
        exclusive,
        k,
        strand,
        samples,
        Some(rule),
        false,
        CALL_CHUNK,
    )?;
    Ok(res.rescue)
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeSet;
    use std::path::{Path, PathBuf};

    use proptest::prelude::*;

    use super::*;
    use crate::config::{Ambiguous, Cut, Frequency};
    use crate::count::{sample_kmers, Accumulator};
    use crate::fasta::for_each_record;
    use crate::refindex::RefPositions;
    use crate::select::select;

    fn data(rel: &str) -> PathBuf {
        PathBuf::from(concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data")).join(rel)
    }

    fn records(path: &Path) -> Vec<(String, Vec<u8>)> {
        let mut out = Vec::new();
        for_each_record(path, |id, seq| {
            out.push((id.to_string(), seq.to_vec()));
            Ok(())
        })
        .unwrap();
        out
    }

    fn refset(strand: Strand) -> RefSet<u64> {
        let path = data("syn_snp/reference.fasta");
        RefSet::<u64>::build(&path, 15, strand).unwrap()
    }

    fn exclusive_syn_snp(strand: Strand) -> Vec<u64> {
        let mut acc = Accumulator::new();
        for (_, seq) in records(&data("syn_snp/variant.fasta")) {
            let sample = sample_kmers::<u64>(&[seq.as_slice()], 15, strand, Ambiguous::SkipKmer);
            acc.add_sample(&sample);
        }
        let refs = refset(strand);
        let sel = select(&acc, &refs, Frequency::Prevalence, Cut::Classical).unwrap();
        sel.exclusive.into_iter().map(|(kmer, _)| kmer).collect()
    }

    fn mutate(seq: &[u8], positions_1based: &[usize]) -> Vec<u8> {
        let mut out = seq.to_vec();
        for &pos in positions_1based {
            let idx = pos - 1;
            out[idx] = match out[idx] {
                b'A' | b'a' => b'C',
                b'C' | b'c' => b'G',
                b'G' | b'g' => b'T',
                b'T' | b't' => b'A',
                other => other,
            };
        }
        out
    }

    #[test]
    fn s01_runs() {
        let recs = records(&data("syn_snp/variant.fasta"));
        let (_, seq) = recs.iter().find(|(id, _)| id == "s01").unwrap();
        let refs = refset(Strand::Stranded);
        let excl = exclusive_syn_snp(Strand::Stranded);
        let scan = find_runs(seq, 15, Strand::Stranded, &refs, &excl);

        let starts: Vec<usize> = scan.runs.iter().map(|r| r.start).collect();
        assert_eq!(starts, vec![5, 35, 65, 95, 125, 3035, 3085, 3135]);
        assert!(scan.runs.iter().all(|r| r.len == 15));
        let info: Vec<usize> = scan
            .runs
            .iter()
            .filter(|r| r.informative)
            .map(|r| r.start)
            .collect();
        assert_eq!(info, vec![3035, 3085]);
        assert_eq!(scan.runs_discarded_edge, 0);
        assert_eq!(scan.runs_discarded_ambiguous, 0);
    }

    #[test]
    fn s20_runs() {
        let recs = records(&data("syn_snp/variant.fasta"));
        let (_, seq) = recs.iter().find(|(id, _)| id == "s20").unwrap();
        let refs = refset(Strand::Stranded);
        let excl = exclusive_syn_snp(Strand::Stranded);
        let scan = find_runs(seq, 15, Strand::Stranded, &refs, &excl);

        let starts: Vec<usize> = scan.runs.iter().map(|r| r.start).collect();
        assert_eq!(starts, vec![2855, 2885, 2915, 2945, 2975, 3035]);
        assert!(scan.runs.iter().all(|r| r.len == 15));
        let info: Vec<usize> = scan
            .runs
            .iter()
            .filter(|r| r.informative)
            .map(|r| r.start)
            .collect();
        assert_eq!(info, vec![3035]);
    }

    #[test]
    fn canonical_same_runs() {
        let recs = records(&data("syn_snp/variant.fasta"));
        let (_, seq) = recs.iter().find(|(id, _)| id == "s01").unwrap();
        let refs = refset(Strand::Canonical);
        let excl = exclusive_syn_snp(Strand::Canonical);
        let scan = find_runs(seq, 15, Strand::Canonical, &refs, &excl);

        let starts: Vec<usize> = scan.runs.iter().map(|r| r.start).collect();
        assert_eq!(starts, vec![5, 35, 65, 95, 125, 3035, 3085, 3135]);
        assert!(scan.runs.iter().all(|r| r.len == 15));
        let info: Vec<usize> = scan
            .runs
            .iter()
            .filter(|r| r.informative)
            .map(|r| r.start)
            .collect();
        assert_eq!(info, vec![3035, 3085]);
    }

    #[test]
    fn flanks() {
        let recs = records(&data("syn_snp/variant.fasta"));
        let (_, seq) = recs.iter().find(|(id, _)| id == "s01").unwrap();
        let refs = refset(Strand::Stranded);
        let excl = exclusive_syn_snp(Strand::Stranded);
        let scan = find_runs(seq, 15, Strand::Stranded, &refs, &excl);

        let run = scan.runs.iter().find(|r| r.start == 3035).unwrap();
        assert_eq!(run.left_flank(), 3034);
        assert_eq!(run.right_flank(), 3050);
    }

    #[test]
    fn start_edge_discarded() {
        let (_, ref_seq) = records(&data("syn_snp/reference.fasta"))
            .into_iter()
            .next()
            .unwrap();
        let positions: Vec<usize> = (1..=20).collect();
        let seq = mutate(&ref_seq, &positions);
        let refs = refset(Strand::Stranded);
        let scan = find_runs(&seq, 15, Strand::Stranded, &refs, &[]);

        assert!(scan.runs.is_empty());
        assert_eq!(scan.runs_discarded_edge, 1);
    }

    #[test]
    fn end_edge_discarded() {
        let (_, ref_seq) = records(&data("syn_snp/reference.fasta"))
            .into_iter()
            .next()
            .unwrap();
        let positions: Vec<usize> = (3196..=3200).collect();
        let seq = mutate(&ref_seq, &positions);
        let refs = refset(Strand::Stranded);
        let scan = find_runs(&seq, 15, Strand::Stranded, &refs, &[]);

        assert!(scan.runs.is_empty());
        assert_eq!(scan.runs_discarded_edge, 1);
    }

    #[test]
    fn ambiguous_neighbour_discarded() {
        let (_, ref_seq) = records(&data("syn_snp/reference.fasta"))
            .into_iter()
            .next()
            .unwrap();
        let mut seq = mutate(&ref_seq, &[991]);
        seq[1000] = b'N';
        let refs = refset(Strand::Stranded);
        let scan = find_runs(&seq, 15, Strand::Stranded, &refs, &[]);

        assert!(scan.runs.is_empty());
        assert_eq!(scan.runs_discarded_ambiguous, 1);
    }

    #[test]
    fn distant_n_keeps_run() {
        let (_, ref_seq) = records(&data("syn_snp/reference.fasta"))
            .into_iter()
            .next()
            .unwrap();
        let mut seq = mutate(&ref_seq, &[501]);
        seq[1000] = b'N';
        let refs = refset(Strand::Stranded);
        let scan = find_runs(&seq, 15, Strand::Stranded, &refs, &[]);

        assert_eq!(
            scan.runs,
            vec![Run {
                start: 486,
                len: 15,
                informative: false,
            }]
        );
        assert_eq!(scan.runs_discarded_edge, 0);
        assert_eq!(scan.runs_discarded_ambiguous, 0);
    }

    #[test]
    fn short_contig() {
        let refs = refset(Strand::Stranded);
        let scan = find_runs(b"ACGTACGTAC", 15, Strand::Stranded, &refs, &[]);
        assert_eq!(scan, RunScan::default());
    }

    fn reverse_complement(s: &[u8]) -> Vec<u8> {
        s.iter()
            .rev()
            .map(|&b| decode(complement(encode(b).unwrap())))
            .collect()
    }

    fn find_runs_all_exclusive(
        seq: &[u8],
        k: usize,
        strand: Strand,
        refset: &RefSet<u64>,
    ) -> RunScan {
        let canonical = strand == Strand::Canonical;
        let mut exclusive: Vec<u64> = KmerIter::<u64>::new(seq, k, canonical)
            .map(|(_, kmer)| kmer)
            .filter(|&kmer| !refset.contains(kmer))
            .collect();
        exclusive.sort_unstable();
        exclusive.dedup();
        find_runs(seq, k, strand, refset, &exclusive)
    }

    fn syn_reference() -> Reference {
        Reference::load(&data("syn_snp/reference.fasta")).unwrap()
    }

    #[test]
    fn single_snp() {
        let recs = records(&data("syn_snp/variant.fasta"));
        let (_, seq) = recs.iter().find(|(id, _)| id == "s01").unwrap();
        let reference = syn_reference();
        let refs = refset(Strand::Stranded);
        let excl = exclusive_syn_snp(Strand::Stranded);
        let pos = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
        let scan = find_runs(seq, 15, Strand::Stranded, &refs, &excl);

        let run = scan.runs.iter().find(|r| r.start == 3035).unwrap();
        assert_eq!(
            extract_events(seq, run, 15, &reference, &pos),
            RunOutcome::Events(vec![Event {
                contig: 0,
                pos: 3049,
                reference: b"A".to_vec(),
                alt: b"C".to_vec(),
            }])
        );
    }

    #[test]
    fn two_snps_one_run() {
        let reference = syn_reference();
        let ref_seq = &reference.contigs()[0].seq;
        let seq = mutate(ref_seq, &[1500, 1505]);
        let refs = refset(Strand::Stranded);
        let pos = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
        let scan = find_runs_all_exclusive(&seq, 15, Strand::Stranded, &refs);

        assert_eq!(scan.runs.len(), 1);
        assert_eq!(scan.runs[0].len, 20);
        assert_eq!(
            extract_events(&seq, &scan.runs[0], 15, &reference, &pos),
            RunOutcome::Events(vec![
                Event {
                    contig: 0,
                    pos: 1499,
                    reference: vec![ref_seq[1499]],
                    alt: vec![seq[1499]],
                },
                Event {
                    contig: 0,
                    pos: 1504,
                    reference: vec![ref_seq[1504]],
                    alt: vec![seq[1504]],
                },
            ])
        );
    }

    #[test]
    fn adjacent_snps() {
        let reference = syn_reference();
        let ref_seq = &reference.contigs()[0].seq;
        let seq = mutate(ref_seq, &[1500, 1501]);
        let refs = refset(Strand::Stranded);
        let pos = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
        let scan = find_runs_all_exclusive(&seq, 15, Strand::Stranded, &refs);

        assert_eq!(scan.runs.len(), 1);
        assert_eq!(
            extract_events(&seq, &scan.runs[0], 15, &reference, &pos),
            RunOutcome::Events(vec![
                Event {
                    contig: 0,
                    pos: 1499,
                    reference: vec![ref_seq[1499]],
                    alt: vec![seq[1499]],
                },
                Event {
                    contig: 0,
                    pos: 1500,
                    reference: vec![ref_seq[1500]],
                    alt: vec![seq[1500]],
                },
            ])
        );
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(64))]

        #[test]
        fn planted_snps_recovered(
            positions in proptest::collection::vec(41usize..=3160, 1..=5),
        ) {
            let mut positions = positions;
            positions.sort_unstable();
            prop_assume!(positions.windows(2).all(|w| w[1] - w[0] >= 40));

            let reference = syn_reference();
            let ref_seq = &reference.contigs()[0].seq;
            let seq = mutate(ref_seq, &positions);
            let refs = refset(Strand::Stranded);
            let pos = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
            let scan = find_runs_all_exclusive(&seq, 15, Strand::Stranded, &refs);

            let mut got = BTreeSet::new();
            for run in &scan.runs {
                let outcome = extract_events(&seq, run, 15, &reference, &pos);
                let RunOutcome::Events(evs) = outcome else {
                    return Err(TestCaseError::fail(format!("unexpected outcome: {outcome:?}")));
                };
                got.extend(evs);
            }

            let expected: BTreeSet<Event> = positions
                .iter()
                .map(|&p| {
                    let idx = p - 1;
                    Event {
                        contig: 0,
                        pos: idx as u32,
                        reference: vec![ref_seq[idx]],
                        alt: vec![seq[idx]],
                    }
                })
                .collect();
            prop_assert_eq!(got, expected);
        }

        #[test]
        fn apply_roundtrip(
            edits in proptest::collection::vec(
                (40usize..3130, 1usize..=30, any::<bool>(), "[ACGT]{30}"),
                1..=5,
            ),
        ) {
            let mut edits = edits;
            edits.sort_by_key(|e| e.0);
            prop_assume!(edits.windows(2).all(|w| w[1].0 - w[0].0 >= 60));

            let reference = syn_reference();
            let ref_seq = &reference.contigs()[0].seq;
            let mut sample = ref_seq.clone();
            for &(p, len, is_ins, ref ins_str) in edits.iter().rev() {
                if is_ins {
                    sample.splice(p..p, ins_str.as_bytes()[..len].iter().copied());
                } else {
                    sample.drain(p..p + len);
                }
            }

            let refs = refset(Strand::Stranded);
            let pos = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
            let scan = find_runs_all_exclusive(&sample, 15, Strand::Stranded, &refs);

            let mut all_events = Vec::new();
            for run in &scan.runs {
                let outcome = extract_events(&sample, run, 15, &reference, &pos);
                let RunOutcome::Events(evs) = outcome else {
                    return Err(TestCaseError::fail(format!("unexpected outcome: {outcome:?}")));
                };
                all_events.extend(evs);
            }
            prop_assert_eq!(apply_events(ref_seq, &all_events), sample);
        }

        #[test]
        fn mixed_roundtrip(
            (p, len, insertion, bases, gap) in (
                60usize..3100,
                1usize..=10,
                any::<bool>(),
                "[ACGT]{10}",
                3usize..=8,
            ),
        ) {
            let reference = syn_reference();
            let ref_seq = &reference.contigs()[0].seq;
            let q = p + if insertion { 0 } else { len } + gap;
            let mut sample = mutate(ref_seq, &[q + 1]);
            if insertion {
                sample.splice(p..p, bases.as_bytes()[..len].iter().copied());
            } else {
                sample.drain(p..p + len);
            }

            let refs = refset(Strand::Stranded);
            let pos = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
            let scan = find_runs_all_exclusive(&sample, 15, Strand::Stranded, &refs);

            let mut all_events = Vec::new();
            for run in &scan.runs {
                let outcome = extract_events(&sample, run, 15, &reference, &pos);
                let RunOutcome::Events(evs) = outcome else {
                    return Err(TestCaseError::fail(format!("unexpected outcome: {outcome:?}")));
                };
                all_events.extend(evs);
            }
            prop_assert_eq!(apply_events(ref_seq, &all_events), sample);
        }
    }

    #[test]
    fn reverse_strand_sample() {
        let reference = syn_reference();
        let ref_seq = &reference.contigs()[0].seq;
        let mutated = mutate(ref_seq, &[3050]);
        let sample = reverse_complement(&mutated);
        let refs = refset(Strand::Canonical);
        let pos = RefPositions::<u64>::build(&reference, 15, Strand::Canonical).unwrap();
        let scan = find_runs_all_exclusive(&sample, 15, Strand::Canonical, &refs);

        assert_eq!(scan.runs.len(), 1);
        assert_eq!(
            extract_events(&sample, &scan.runs[0], 15, &reference, &pos),
            RunOutcome::Events(vec![Event {
                contig: 0,
                pos: 3049,
                reference: b"A".to_vec(),
                alt: b"C".to_vec(),
            }])
        );
    }

    #[test]
    fn walk_out_non_unique_flank() {
        let base = syn_reference();
        let ref_seq = &base.contigs()[0].seq;
        let dup = ref_seq[1480..1500].to_vec();
        let reference = Reference::from_records(vec![
            ("syn_ref".into(), ref_seq.to_vec()),
            ("dup".into(), dup.clone()),
        ]);
        let seqs: [&[u8]; 2] = [ref_seq, &dup];
        let refs = RefSet::<u64>::from_sequences(&seqs, 15, Strand::Stranded).unwrap();
        let pos = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
        let seq = mutate(ref_seq, &[1501]);
        let scan = find_runs_all_exclusive(&seq, 15, Strand::Stranded, &refs);

        assert_eq!(scan.runs.len(), 1);
        assert_eq!(scan.runs[0].start, 1486);
        let placed = place_flank(&seq, 1485, true, 15, &pos);
        assert_eq!(placed.map(|(w, _)| w), Some(1479));
        assert_eq!(
            extract_events(&seq, &scan.runs[0], 15, &reference, &pos),
            RunOutcome::Events(vec![Event {
                contig: 0,
                pos: 1500,
                reference: vec![ref_seq[1500]],
                alt: vec![seq[1500]],
            }])
        );
    }

    #[test]
    fn unplaced_beyond_32() {
        let base = syn_reference();
        let ref_seq = &base.contigs()[0].seq;
        let dup = ref_seq[1440..1500].to_vec();
        let reference = Reference::from_records(vec![
            ("syn_ref".into(), ref_seq.to_vec()),
            ("dup".into(), dup.clone()),
        ]);
        let seqs: [&[u8]; 2] = [ref_seq, &dup];
        let refs = RefSet::<u64>::from_sequences(&seqs, 15, Strand::Stranded).unwrap();
        let pos = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
        let seq = mutate(ref_seq, &[1501]);
        let scan = find_runs_all_exclusive(&seq, 15, Strand::Stranded, &refs);

        assert_eq!(scan.runs.len(), 1);
        assert_eq!(
            extract_events(&seq, &scan.runs[0], 15, &reference, &pos),
            RunOutcome::Unplaced
        );
    }

    fn apply_events(reference: &[u8], events: &[Event]) -> Vec<u8> {
        let mut sorted = events.to_vec();
        sorted.sort_by_key(|e| std::cmp::Reverse(e.pos));
        let mut out = reference.to_vec();
        for ev in sorted {
            let pos = ev.pos as usize;
            let end = pos + ev.reference.len();
            assert_eq!(&out[pos..end], ev.reference.as_slice());
            out.splice(pos..end, ev.alt);
        }
        out
    }

    #[test]
    fn deletion_200() {
        let reference = syn_reference();
        let ref_seq = &reference.contigs()[0].seq;
        let mut seq = ref_seq[..1500].to_vec();
        seq.extend_from_slice(&ref_seq[1700..]);
        let refs = refset(Strand::Stranded);
        let pos = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
        let scan = find_runs_all_exclusive(&seq, 15, Strand::Stranded, &refs);

        assert_eq!(scan.runs.len(), 1);
        assert_eq!(
            extract_events(&seq, &scan.runs[0], 15, &reference, &pos),
            RunOutcome::Signal(Signal {
                kind: SignalKind::Del,
                left_contig: 0,
                left_pos: 1486,
                left_reverse: false,
                right_contig: 0,
                right_pos: 1700,
                right_reverse: false,
                length: 200,
            })
        );
    }

    #[test]
    fn insertion_120() {
        let reference = syn_reference();
        let ref_seq = &reference.contigs()[0].seq;
        let mut seq = ref_seq[..1500].to_vec();
        for _ in 0..30 {
            seq.extend_from_slice(b"ACGT");
        }
        seq.extend_from_slice(&ref_seq[1500..]);
        let refs = refset(Strand::Stranded);
        let pos = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
        let scan = find_runs_all_exclusive(&seq, 15, Strand::Stranded, &refs);

        assert_eq!(scan.runs.len(), 1);
        assert_eq!(
            extract_events(&seq, &scan.runs[0], 15, &reference, &pos),
            RunOutcome::Signal(Signal {
                kind: SignalKind::Ins,
                left_contig: 0,
                left_pos: 1485,
                left_reverse: false,
                right_contig: 0,
                right_pos: 1500,
                right_reverse: false,
                length: 120,
            })
        );
    }

    #[test]
    fn deletion_49_is_event() {
        let reference = syn_reference();
        let ref_seq = &reference.contigs()[0].seq;
        let mut seq = ref_seq[..1500].to_vec();
        seq.extend_from_slice(&ref_seq[1549..]);
        let refs = refset(Strand::Stranded);
        let pos = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
        let scan = find_runs_all_exclusive(&seq, 15, Strand::Stranded, &refs);

        assert_eq!(scan.runs.len(), 1);
        let outcome = extract_events(&seq, &scan.runs[0], 15, &reference, &pos);
        let RunOutcome::Events(evs) = outcome else {
            panic!("expected events");
        };
        assert_eq!(evs.len(), 1);
        assert_eq!(evs[0].pos, 1499);
        assert_eq!(evs[0].reference.len(), 50);
        assert_eq!(evs[0].alt, b"G");
    }

    #[test]
    fn deletion_50_is_signal() {
        let reference = syn_reference();
        let ref_seq = &reference.contigs()[0].seq;
        let mut seq = ref_seq[..1500].to_vec();
        seq.extend_from_slice(&ref_seq[1550..]);
        let refs = refset(Strand::Stranded);
        let pos = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
        let scan = find_runs_all_exclusive(&seq, 15, Strand::Stranded, &refs);

        assert_eq!(scan.runs.len(), 1);
        assert_eq!(
            extract_events(&seq, &scan.runs[0], 15, &reference, &pos),
            RunOutcome::Signal(Signal {
                kind: SignalKind::Del,
                left_contig: 0,
                left_pos: 1486,
                left_reverse: false,
                right_contig: 0,
                right_pos: 1550,
                right_reverse: false,
                length: 50,
            })
        );
    }

    #[test]
    fn inversion() {
        let reference = syn_reference();
        let ref_seq = &reference.contigs()[0].seq;
        let mut seq = ref_seq[..1000].to_vec();
        seq.extend_from_slice(&reverse_complement(&ref_seq[1000..1300]));
        seq.extend_from_slice(&ref_seq[1300..]);
        let refs = refset(Strand::Canonical);
        let pos = RefPositions::<u64>::build(&reference, 15, Strand::Canonical).unwrap();
        let scan = find_runs_all_exclusive(&seq, 15, Strand::Canonical, &refs);

        assert_eq!(scan.runs.len(), 2);
        assert_eq!(scan.runs[0].start, 987);
        assert_eq!(scan.runs[1].start, 1286);
        assert_eq!(
            extract_events(&seq, &scan.runs[0], 15, &reference, &pos),
            RunOutcome::Signal(Signal {
                kind: SignalKind::Inv,
                left_contig: 0,
                left_pos: 986,
                left_reverse: false,
                right_contig: 0,
                right_pos: 1285,
                right_reverse: true,
                length: 0,
            })
        );
        assert_eq!(
            extract_events(&seq, &scan.runs[1], 15, &reference, &pos),
            RunOutcome::Signal(Signal {
                kind: SignalKind::Inv,
                left_contig: 0,
                left_pos: 1000,
                left_reverse: true,
                right_contig: 0,
                right_pos: 1299,
                right_reverse: false,
                length: 0,
            })
        );
    }

    #[test]
    fn fused_contigs_bnd() {
        let path = data("syn_multi/reference.fasta");
        let reference = Reference::load(&path).unwrap();
        let refs = RefSet::<u64>::build(&path, 15, Strand::Stranded).unwrap();
        let pos = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
        let mut seq = reference.contigs()[0].seq.clone();
        seq.extend_from_slice(&reference.contigs()[2].seq);
        let scan = find_runs_all_exclusive(&seq, 15, Strand::Stranded, &refs);

        assert_eq!(scan.runs.len(), 1);
        assert_eq!(scan.runs[0].start, 1186);
        assert_eq!(
            extract_events(&seq, &scan.runs[0], 15, &reference, &pos),
            RunOutcome::Signal(Signal {
                kind: SignalKind::Bnd,
                left_contig: 0,
                left_pos: 1185,
                left_reverse: false,
                right_contig: 2,
                right_pos: 0,
                right_reverse: false,
                length: 0,
            })
        );
    }

    #[test]
    fn tandem_duplication_bnd() {
        let reference = syn_reference();
        let ref_seq = &reference.contigs()[0].seq;
        let mut seq = ref_seq[..1600].to_vec();
        seq.extend_from_slice(&ref_seq[1500..]);
        let refs = refset(Strand::Stranded);
        let pos = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
        let scan = find_runs_all_exclusive(&seq, 15, Strand::Stranded, &refs);

        assert_eq!(scan.runs.len(), 1);
        assert_eq!(scan.runs[0].start, 1586);
        assert_eq!(
            extract_events(&seq, &scan.runs[0], 15, &reference, &pos),
            RunOutcome::Signal(Signal {
                kind: SignalKind::Bnd,
                left_contig: 0,
                left_pos: 1585,
                left_reverse: false,
                right_contig: 0,
                right_pos: 1500,
                right_reverse: false,
                length: 0,
            })
        );
    }

    #[test]
    fn syn_indel_events() {
        let recs = records(&data("syn_indel/variant.fasta"));
        let (_, seq) = recs.iter().find(|(id, _)| id == "s01").unwrap();
        let reference = syn_reference();
        let refs = refset(Strand::Stranded);
        let pos = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
        let scan = find_runs_all_exclusive(seq, 15, Strand::Stranded, &refs);

        assert_eq!(scan.runs.len(), 2);
        assert_eq!(
            extract_events(seq, &scan.runs[0], 15, &reference, &pos),
            RunOutcome::Events(vec![Event {
                contig: 0,
                pos: 998,
                reference: b"CACG".to_vec(),
                alt: b"C".to_vec(),
            }])
        );
        assert_eq!(
            extract_events(seq, &scan.runs[1], 15, &reference, &pos),
            RunOutcome::Events(vec![Event {
                contig: 0,
                pos: 1999,
                reference: b"A".to_vec(),
                alt: b"AACG".to_vec(),
            }])
        );
    }

    #[test]
    fn syn_indel_reverse_complement() {
        let recs = records(&data("syn_indel/variant.fasta"));
        let (_, seq) = recs.iter().find(|(id, _)| id == "s01").unwrap();
        let sample = reverse_complement(seq);
        let reference = syn_reference();
        let refs = refset(Strand::Canonical);
        let pos = RefPositions::<u64>::build(&reference, 15, Strand::Canonical).unwrap();
        let scan = find_runs_all_exclusive(&sample, 15, Strand::Canonical, &refs);

        assert_eq!(scan.runs.len(), 2);
        let mut got = BTreeSet::new();
        for run in &scan.runs {
            let RunOutcome::Events(evs) = extract_events(&sample, run, 15, &reference, &pos) else {
                panic!("expected events");
            };
            got.extend(evs);
        }
        let expected = BTreeSet::from([
            Event {
                contig: 0,
                pos: 998,
                reference: b"CACG".to_vec(),
                alt: b"C".to_vec(),
            },
            Event {
                contig: 0,
                pos: 1999,
                reference: b"A".to_vec(),
                alt: b"AACG".to_vec(),
            },
        ]);
        assert_eq!(got, expected);
    }

    #[test]
    fn syn_indel_apply() {
        let recs = records(&data("syn_indel/variant.fasta"));
        let (_, seq) = recs.iter().find(|(id, _)| id == "s01").unwrap();
        let reference = syn_reference();
        let ref_seq = &reference.contigs()[0].seq;
        let refs = refset(Strand::Stranded);
        let pos = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
        let scan = find_runs_all_exclusive(seq, 15, Strand::Stranded, &refs);

        let mut events = Vec::new();
        for run in &scan.runs {
            let RunOutcome::Events(evs) = extract_events(seq, run, 15, &reference, &pos) else {
                panic!("expected events");
            };
            events.extend(evs);
        }
        assert_eq!(apply_events(ref_seq, &events), *seq);
    }

    #[test]
    fn overlap_case() {
        let base = syn_reference();
        let ref_seq = &base.contigs()[0].seq;
        let mut h = ref_seq[..1500].to_vec();
        h.extend_from_slice(&[b'A'; 20]);
        h.extend_from_slice(&ref_seq[1500..]);

        let mut sample = h.clone();
        sample.remove(1505);

        let reference = Reference::from_records(vec![("h".into(), h.clone())]);
        let seqs: [&[u8]; 1] = [&h];
        let refs = RefSet::<u64>::from_sequences(&seqs, 31, Strand::Stranded).unwrap();
        let pos = RefPositions::<u64>::build(&reference, 31, Strand::Stranded).unwrap();
        let scan = find_runs_all_exclusive(&sample, 31, Strand::Stranded, &refs);

        assert_eq!(scan.runs.len(), 1);
        assert_eq!(scan.runs[0].len, 11);
        assert_eq!(
            extract_events(&sample, &scan.runs[0], 31, &reference, &pos),
            RunOutcome::Events(vec![Event {
                contig: 0,
                pos: 1499,
                reference: b"GA".to_vec(),
                alt: b"G".to_vec(),
            }])
        );
    }

    #[test]
    fn align_insertion() {
        let seq = b"GGACGTACGTACGG";
        let got = alignment_events(0, seq, 2, 0, b"ACGTACGTAC", b"ACGTTACGTAC")
            .map(|v| v.into_iter().map(|(e, _)| e).collect());
        assert_eq!(
            got,
            Some(vec![Event {
                contig: 0,
                pos: 4,
                reference: b"G".to_vec(),
                alt: b"GT".to_vec(),
            }])
        );
    }

    #[test]
    fn align_deletion() {
        let seq = b"GGACGTTTGCAGG";
        let got = alignment_events(0, seq, 2, 0, b"ACGTTTGCA", b"ACGTGCA")
            .map(|v| v.into_iter().map(|(e, _)| e).collect());
        assert_eq!(
            got,
            Some(vec![Event {
                contig: 0,
                pos: 4,
                reference: b"GTT".to_vec(),
                alt: b"G".to_vec(),
            }])
        );
    }

    #[test]
    fn align_snp_and_deletion() {
        let seq = b"TTGATCCAGTCATT";
        let got = alignment_events(0, seq, 2, 0, b"GATCCAGTCA", b"GTTCCGTCA")
            .map(|v| v.into_iter().map(|(e, _)| e).collect());
        assert_eq!(
            got,
            Some(vec![
                Event {
                    contig: 0,
                    pos: 3,
                    reference: b"A".to_vec(),
                    alt: b"T".to_vec(),
                },
                Event {
                    contig: 0,
                    pos: 6,
                    reference: b"CA".to_vec(),
                    alt: b"C".to_vec(),
                },
            ])
        );
    }

    #[test]
    fn align_insertion_and_snp() {
        let seq = b"CCTTAGGCATCC";
        let got = alignment_events(0, seq, 2, 0, b"TTAGGCAT", b"TTCAGGGCAT")
            .map(|v| v.into_iter().map(|(e, _)| e).collect());
        assert_eq!(
            got,
            Some(vec![
                Event {
                    contig: 0,
                    pos: 3,
                    reference: b"T".to_vec(),
                    alt: b"TCA".to_vec(),
                },
                Event {
                    contig: 0,
                    pos: 4,
                    reference: b"A".to_vec(),
                    alt: b"G".to_vec(),
                },
            ])
        );
    }

    #[test]
    fn complex_deletion() {
        let reference = syn_reference();
        let ref_seq = &reference.contigs()[0].seq;
        let mut sample = mutate(ref_seq, &[1501]);
        sample.drain(1505..1508);
        let refs = refset(Strand::Stranded);
        let pos = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
        let scan = find_runs_all_exclusive(&sample, 15, Strand::Stranded, &refs);

        assert_eq!(scan.runs.len(), 1);
        assert_eq!(
            extract_events(&sample, &scan.runs[0], 15, &reference, &pos),
            RunOutcome::Events(vec![
                Event {
                    contig: 0,
                    pos: 1500,
                    reference: b"C".to_vec(),
                    alt: b"G".to_vec(),
                },
                Event {
                    contig: 0,
                    pos: 1503,
                    reference: b"TCAC".to_vec(),
                    alt: b"T".to_vec(),
                },
            ])
        );
    }

    #[test]
    fn complex_insertion() {
        let reference = syn_reference();
        let ref_seq = &reference.contigs()[0].seq;
        let mut sample = mutate(ref_seq, &[1501]);
        sample.splice(1505..1505, b"TTG".iter().copied());
        let refs = refset(Strand::Stranded);
        let pos = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
        let scan = find_runs_all_exclusive(&sample, 15, Strand::Stranded, &refs);

        assert_eq!(scan.runs.len(), 1);
        assert_eq!(
            extract_events(&sample, &scan.runs[0], 15, &reference, &pos),
            RunOutcome::Events(vec![
                Event {
                    contig: 0,
                    pos: 1500,
                    reference: b"C".to_vec(),
                    alt: b"G".to_vec(),
                },
                Event {
                    contig: 0,
                    pos: 1504,
                    reference: b"C".to_vec(),
                    alt: b"CTTG".to_vec(),
                },
            ])
        );
    }

    fn record_samples(rel: &str) -> Vec<(String, Vec<Vec<u8>>)> {
        records(&data(rel))
            .into_iter()
            .map(|(id, seq)| (id, vec![seq]))
            .collect()
    }

    fn multi_samples(rel: &str) -> Vec<(String, Vec<Vec<u8>>)> {
        let mut paths: Vec<PathBuf> = std::fs::read_dir(data(rel))
            .unwrap()
            .map(|entry| entry.unwrap().path())
            .filter(|path| path.is_file())
            .collect();
        paths.sort();
        paths
            .into_iter()
            .map(|path| {
                let name = path.file_stem().unwrap().to_str().unwrap().to_string();
                let contigs = records(&path).into_iter().map(|(_, seq)| seq).collect();
                (name, contigs)
            })
            .collect()
    }

    fn syn_exclusive(
        ref_path: &Path,
        strand: Strand,
        samples: &[(String, Vec<Vec<u8>>)],
    ) -> (Reference, RefSet<u64>, RefPositions<u64>, Vec<u64>) {
        let reference = Reference::load(ref_path).unwrap();
        let refset = RefSet::<u64>::build(ref_path, 15, strand).unwrap();
        let positions = RefPositions::<u64>::build(&reference, 15, strand).unwrap();
        let mut acc = Accumulator::new();
        for (_, contigs) in samples {
            let slices: Vec<&[u8]> = contigs.iter().map(Vec::as_slice).collect();
            let sample = sample_kmers::<u64>(&slices, 15, strand, Ambiguous::SkipKmer);
            acc.add_sample(&sample);
        }
        let sel = select(&acc, &refset, Frequency::Prevalence, Cut::Classical).unwrap();
        let exclusive = sel.exclusive.into_iter().map(|(kmer, _)| kmer).collect();
        (reference, refset, positions, exclusive)
    }

    fn syn_calls(fixture: &str, strand: Strand, samples: &[(String, Vec<Vec<u8>>)]) -> Calls {
        let ref_path = data(&format!("{fixture}/reference.fasta"));
        let (reference, refset, positions, exclusive) = syn_exclusive(&ref_path, strand, samples);
        let ctx = CallContext {
            reference: &reference,
            refset: &refset,
            positions: &positions,
            exclusive: &exclusive,
            k: 15,
            strand,
        };
        call_class(&ctx, samples)
    }

    #[test]
    fn syn_snp_class() {
        let samples = record_samples("syn_snp/variant.fasta");
        let calls = syn_calls("syn_snp", Strand::Stranded, &samples);

        assert_eq!(calls.events.len(), 2);
        assert_eq!(
            calls.events[0],
            CalledEvent {
                event: Event {
                    contig: 0,
                    pos: 3049,
                    reference: b"A".to_vec(),
                    alt: b"C".to_vec(),
                },
                kind: EventKind::Snp,
                samples: (0..20).collect(),
                aligned: Vec::new(),
                n_kmers: 15,
            }
        );
        assert_eq!(
            calls.events[1],
            CalledEvent {
                event: Event {
                    contig: 0,
                    pos: 3099,
                    reference: b"C".to_vec(),
                    alt: b"G".to_vec(),
                },
                kind: EventKind::Snp,
                samples: (0..18).collect(),
                aligned: Vec::new(),
                n_kmers: 15,
            }
        );
        assert_eq!(calls.n_samples, 20);
        let expected_names: Vec<String> = (1..=20).map(|i| format!("s{i:02}")).collect();
        assert_eq!(calls.sample_names, expected_names);
        assert_eq!(calls.stats.runs, 140);
        assert_eq!(calls.stats.informative_runs, 38);
        assert!(calls.signals.is_empty());
        assert_eq!(calls.stats.unplaced, 0);
        assert_eq!(calls.stats.unsupported, 0);
    }

    #[test]
    fn syn_multi_canonical() {
        let samples = multi_samples("syn_multi/samples");
        let calls = syn_calls("syn_multi", Strand::Canonical, &samples);

        assert_eq!(calls.events.len(), 2);
        assert_eq!(
            calls.events[0].event,
            Event {
                contig: 2,
                pos: 849,
                reference: b"A".to_vec(),
                alt: b"C".to_vec(),
            }
        );
        assert_eq!(calls.events[0].samples, (0..20).collect::<Vec<u32>>());
        assert_eq!(
            calls.events[1].event,
            Event {
                contig: 2,
                pos: 899,
                reference: b"C".to_vec(),
                alt: b"G".to_vec(),
            }
        );
        assert_eq!(calls.events[1].samples, (0..18).collect::<Vec<u32>>());
    }

    #[test]
    fn syn_indel_class() {
        let samples = record_samples("syn_indel/variant.fasta");
        let calls = syn_calls("syn_indel", Strand::Stranded, &samples);

        assert_eq!(calls.events.len(), 2);
        assert_eq!(
            calls.events[0],
            CalledEvent {
                event: Event {
                    contig: 0,
                    pos: 998,
                    reference: b"CACG".to_vec(),
                    alt: b"C".to_vec(),
                },
                kind: EventKind::Del,
                samples: (0..20).collect(),
                aligned: Vec::new(),
                n_kmers: 13,
            }
        );
        assert_eq!(
            calls.events[1],
            CalledEvent {
                event: Event {
                    contig: 0,
                    pos: 1999,
                    reference: b"A".to_vec(),
                    alt: b"AACG".to_vec(),
                },
                kind: EventKind::Ins,
                samples: (0..20).collect(),
                aligned: Vec::new(),
                n_kmers: 17,
            }
        );
    }

    #[test]
    fn threads_and_order_invariant() {
        let samples = record_samples("syn_snp/variant.fasta");
        let ref_path = data("syn_snp/reference.fasta");
        let (reference, refset, positions, exclusive) =
            syn_exclusive(&ref_path, Strand::Stranded, &samples);
        let ctx = CallContext {
            reference: &reference,
            refset: &refset,
            positions: &positions,
            exclusive: &exclusive,
            k: 15,
            strand: Strand::Stranded,
        };

        let c1 = rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .unwrap()
            .install(|| call_class(&ctx, &samples));
        let c4 = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap()
            .install(|| call_class(&ctx, &samples));
        let mut reversed = samples;
        reversed.reverse();
        let c_rev = call_class(&ctx, &reversed);

        assert_eq!(c1, c4);
        assert_eq!(c1, c_rev);
    }

    #[test]
    fn aggregate_dedups_samples() {
        let ev = Event {
            contig: 0,
            pos: 10,
            reference: b"A".to_vec(),
            alt: b"C".to_vec(),
        };
        let sb = SampleCalls {
            events: vec![(ev.clone(), vec![1u64, 2]), (ev.clone(), vec![2, 3])],
            ..Default::default()
        };
        let sa = SampleCalls {
            events: vec![(ev, vec![3u64])],
            ..Default::default()
        };
        let calls = aggregate(vec![("b".to_string(), sb), ("a".to_string(), sa)]);

        assert_eq!(calls.sample_names, vec!["a", "b"]);
        assert_eq!(calls.events.len(), 1);
        assert_eq!(calls.events[0].samples, vec![0, 1]);
        assert_eq!(calls.events[0].n_kmers, 3);
    }

    #[test]
    fn aggregate_support() {
        let e1 = Event {
            contig: 0,
            pos: 10,
            reference: b"A".to_vec(),
            alt: b"C".to_vec(),
        };
        let e2 = Event {
            contig: 0,
            pos: 20,
            reference: b"A".to_vec(),
            alt: b"C".to_vec(),
        };
        let e3 = Event {
            contig: 0,
            pos: 30,
            reference: b"A".to_vec(),
            alt: b"C".to_vec(),
        };
        let sa = SampleCalls {
            events: vec![(e1.clone(), vec![1u64]), (e2.clone(), Vec::new())],
            ..Default::default()
        };
        let sb = SampleCalls {
            events: vec![(e1.clone(), Vec::new()), (e3.clone(), Vec::new())],
            ..Default::default()
        };
        let sc = SampleCalls {
            events: vec![(e1.clone(), Vec::new()), (e1.clone(), vec![2u64])],
            ..Default::default()
        };
        let calls = aggregate(vec![
            ("a".to_string(), sa),
            ("b".to_string(), sb),
            ("c".to_string(), sc),
        ]);

        assert_eq!(calls.events.len(), 1);
        assert_eq!(calls.events[0].event, e1);
        assert_eq!(calls.events[0].samples, vec![0, 1, 2]);
        assert_eq!(calls.events[0].aligned, vec![1]);
        assert_eq!(calls.events[0].n_kmers, 2);
        assert_eq!(
            calls.uncovered,
            vec![
                UncoveredEvent {
                    event: e2,
                    kind: EventKind::Snp,
                    samples: vec![0],
                },
                UncoveredEvent {
                    event: e3,
                    kind: EventKind::Snp,
                    samples: vec![1],
                },
            ]
        );
    }

    #[test]
    fn chunked_equals_aggregate() {
        let samples = record_samples("syn_snp/variant.fasta");
        let ref_path = data("syn_snp/reference.fasta");
        let (reference, refset, positions, exclusive) =
            syn_exclusive(&ref_path, Strand::Stranded, &samples);
        let ctx = CallContext {
            reference: &reference,
            refset: &refset,
            positions: &positions,
            exclusive: &exclusive,
            k: 15,
            strand: Strand::Stranded,
        };
        let expected = aggregate(
            samples
                .iter()
                .map(|(n, c)| {
                    let slices: Vec<&[u8]> = c.iter().map(Vec::as_slice).collect();
                    (n.clone(), call_sample(&ctx, &slices))
                })
                .collect(),
        );
        for s in [1, 3, 1024] {
            assert_eq!(call_class_chunked(&ctx, &samples, s), expected);
        }
    }

    #[test]
    fn same_for_syn_indel_chunks() {
        let samples = record_samples("syn_indel/variant.fasta");
        let ref_path = data("syn_indel/reference.fasta");
        let (reference, refset, positions, exclusive) =
            syn_exclusive(&ref_path, Strand::Stranded, &samples);
        let ctx = CallContext {
            reference: &reference,
            refset: &refset,
            positions: &positions,
            exclusive: &exclusive,
            k: 15,
            strand: Strand::Stranded,
        };
        let expected = aggregate(
            samples
                .iter()
                .map(|(n, c)| {
                    let slices: Vec<&[u8]> = c.iter().map(Vec::as_slice).collect();
                    (n.clone(), call_sample(&ctx, &slices))
                })
                .collect(),
        );
        for s in [1, 5] {
            assert_eq!(call_class_chunked(&ctx, &samples, s), expected);
        }
    }

    #[test]
    fn aggregator_any_order() {
        let ev = Event {
            contig: 0,
            pos: 10,
            reference: b"A".to_vec(),
            alt: b"C".to_vec(),
        };
        let sb = SampleCalls {
            events: vec![(ev.clone(), vec![1u64, 2]), (ev.clone(), vec![2, 3])],
            signals: vec![SampleSignal {
                sample: 0,
                sample_contig: 0,
                run_start: 42,
                status: SignalStatus::Unplaced,
                signal: None,
            }],
            ..Default::default()
        };
        let sa = SampleCalls {
            events: vec![(ev, vec![3u64])],
            ..Default::default()
        };
        let expected = aggregate(vec![
            ("b".to_string(), sb.clone()),
            ("a".to_string(), sa.clone()),
        ]);
        let mut agg = Aggregator::new(vec!["a".into(), "b".into()]);
        agg.add(1, sb);
        agg.add(0, sa);
        assert_eq!(agg.finish(), expected);
    }

    type WalkoutInputs = (
        Reference,
        RefSet<u64>,
        RefPositions<u64>,
        Vec<u64>,
        Vec<(String, Vec<Vec<u8>>)>,
    );

    fn walkout_inputs(dup_start: usize) -> WalkoutInputs {
        let base = syn_reference();
        let ref_seq = &base.contigs()[0].seq;
        let dup = ref_seq[dup_start..1500].to_vec();
        let reference = Reference::from_records(vec![
            ("syn_ref".into(), ref_seq.to_vec()),
            ("dup".into(), dup.clone()),
        ]);
        let seqs: [&[u8]; 2] = [ref_seq, &dup];
        let refset = RefSet::<u64>::from_sequences(&seqs, 15, Strand::Stranded).unwrap();
        let positions = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
        let mutated = mutate(ref_seq, &[1501]);
        let samples: Vec<(String, Vec<Vec<u8>>)> = ["a", "b", "c"]
            .into_iter()
            .map(|name| (name.to_string(), vec![mutated.clone()]))
            .collect();
        let mut exclusive: Vec<u64> = samples
            .iter()
            .flat_map(|(_, contigs)| contigs.iter())
            .flat_map(|c| KmerIter::<u64>::new(c, 15, false))
            .map(|(_, kmer)| kmer)
            .filter(|&kmer| !refset.contains(kmer))
            .collect();
        exclusive.sort_unstable();
        exclusive.dedup();
        (reference, refset, positions, exclusive, samples)
    }

    #[test]
    fn anchor_sources_agree() {
        for (fixture, strand, samples) in [
            (
                "syn_snp",
                Strand::Stranded,
                record_samples("syn_snp/variant.fasta"),
            ),
            (
                "syn_multi",
                Strand::Canonical,
                multi_samples("syn_multi/samples"),
            ),
            (
                "syn_indel",
                Strand::Stranded,
                record_samples("syn_indel/variant.fasta"),
            ),
        ] {
            let ref_path = data(&format!("{fixture}/reference.fasta"));
            let (reference, refset, positions, exclusive) =
                syn_exclusive(&ref_path, strand, &samples);
            let ctx = CallContext {
                reference: &reference,
                refset: &refset,
                positions: &positions,
                exclusive: &exclusive,
                k: 15,
                strand,
            };
            let full = call_class(&ctx, &samples);
            let res = call_class_on_demand(&reference, &refset, &exclusive, 15, strand, &samples);
            let (on_demand, _) = res.unwrap();
            assert_eq!(on_demand, full);
        }
    }

    #[test]
    fn anchor_sources_agree_walkout() {
        let base = syn_reference();
        let ref_seq = &base.contigs()[0].seq;
        let mutated = mutate(ref_seq, &[1501]);

        let (reference, refset, positions, exclusive, samples) = walkout_inputs(1480);
        let ctx = CallContext {
            reference: &reference,
            refset: &refset,
            positions: &positions,
            exclusive: &exclusive,
            k: 15,
            strand: Strand::Stranded,
        };
        let full = call_class(&ctx, &samples);
        let res = call_class_on_demand(
            &reference,
            &refset,
            &exclusive,
            15,
            Strand::Stranded,
            &samples,
        );
        let (od, _) = res.unwrap();
        assert_eq!(od, full);
        assert_eq!(od.events.len(), 1);
        assert_eq!(
            od.events[0].event,
            Event {
                contig: 0,
                pos: 1500,
                reference: vec![ref_seq[1500]],
                alt: vec![mutated[1500]],
            }
        );
        assert_eq!(od.events[0].samples, vec![0, 1, 2]);

        let (reference, refset, positions, exclusive, samples) = walkout_inputs(1440);
        let ctx = CallContext {
            reference: &reference,
            refset: &refset,
            positions: &positions,
            exclusive: &exclusive,
            k: 15,
            strand: Strand::Stranded,
        };
        let full = call_class(&ctx, &samples);
        let res = call_class_on_demand(
            &reference,
            &refset,
            &exclusive,
            15,
            Strand::Stranded,
            &samples,
        );
        let (od, _) = res.unwrap();
        assert_eq!(od, full);
        assert_eq!(od.stats.unplaced, 3);
    }

    #[test]
    fn on_demand_memory_proxy() {
        let samples = record_samples("syn_snp/variant.fasta");
        let ref_path = data("syn_snp/reference.fasta");
        let (reference, refset, _, exclusive) =
            syn_exclusive(&ref_path, Strand::Stranded, &samples);
        let res = call_class_on_demand(
            &reference,
            &refset,
            &exclusive,
            15,
            Strand::Stranded,
            &samples,
        );
        let (calls, n_stored) = res.unwrap();
        let runs = usize::try_from(calls.stats.runs).unwrap();
        assert!(n_stored <= 2 * ANCHOR_SPAN * runs);

        let (reference, refset, positions, exclusive, samples) = walkout_inputs(1480);
        let res = call_class_on_demand(
            &reference,
            &refset,
            &exclusive,
            15,
            Strand::Stranded,
            &samples,
        );
        let (calls, n_stored) = res.unwrap();
        let info_runs = usize::try_from(calls.stats.informative_runs).unwrap();
        assert!(n_stored <= 2 * (MAX_WALK + ANCHOR_SPAN) * info_runs);
        assert!(n_stored < positions.n_unique());
    }

    type DecoySetup = (Reference, RefSet<u64>, RefPositions<u64>, Vec<u8>);

    fn decoy_setup() -> DecoySetup {
        let base = syn_reference();
        let ref_seq = &base.contigs()[0].seq;
        assert_eq!(ref_seq[1500], b'C');
        let sample = mutate(ref_seq, &[1501]);
        assert_eq!(sample[1500], b'G');
        let decoy = sample[1493..1508].to_vec();
        let reference = Reference::from_records(vec![
            ("syn_ref".into(), ref_seq.to_vec()),
            ("decoy".into(), decoy.clone()),
        ]);
        let seqs: [&[u8]; 2] = [ref_seq, &decoy];
        let refs = RefSet::<u64>::from_sequences(&seqs, 15, Strand::Stranded).unwrap();
        let positions = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
        (reference, refs, positions, sample)
    }

    #[test]
    fn decoy_kmer_does_not_split() {
        let (reference, refs, positions, sample) = decoy_setup();
        let scan = find_runs_all_exclusive(&sample, 15, Strand::Stranded, &refs);

        assert_eq!(scan.runs.len(), 2);
        assert_eq!(scan.runs[0].start, 1486);
        assert_eq!(scan.runs[0].len, 7);
        assert_eq!(scan.runs[1].start, 1494);
        assert_eq!(scan.runs[1].len, 7);

        let expected = RunOutcome::Events(vec![Event {
            contig: 0,
            pos: 1500,
            reference: b"C".to_vec(),
            alt: b"G".to_vec(),
        }]);
        for run in &scan.runs {
            assert_eq!(
                extract_events(&sample, run, 15, &reference, &positions),
                expected
            );
        }
    }

    #[test]
    fn place_flank_requires_span() {
        let (_, _, positions, sample) = decoy_setup();
        let expected = Anchor {
            contig: 0,
            pos: 1501,
            reverse: false,
        };
        assert_eq!(
            place_flank(&sample, 1493, false, 15, &positions),
            Some((1501, expected))
        );
        let left = place_flank(&sample, 1485, true, 15, &positions).unwrap();
        assert_eq!(left.0, 1485);
        assert_eq!(left.1.pos, 1485);
    }

    #[test]
    fn span_cut_by_contig_start() {
        let recs = records(&data("syn_snp/variant.fasta"));
        let (_, seq) = recs.iter().find(|(id, _)| id == "s01").unwrap();
        let reference = syn_reference();
        let pos = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
        let placed = place_flank(seq, 4, true, 15, &pos).unwrap();
        assert_eq!(placed.0, 4);
        assert_eq!(placed.1.pos, 4);
    }

    #[test]
    fn span_substitution() {
        let reference = syn_reference();
        let ref_seq = &reference.contigs()[0].seq;
        let seq = mutate(ref_seq, &[1500]);
        let refs = refset(Strand::Stranded);
        let pos = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
        let scan = find_runs_all_exclusive(&seq, 15, Strand::Stranded, &refs);

        assert_eq!(scan.runs.len(), 1);
        assert_eq!(
            extract_spanned_events(&seq, &scan.runs[0], 15, &reference, &pos),
            SpannedOutcome::Events(vec![(
                Event {
                    contig: 0,
                    pos: 1499,
                    reference: vec![ref_seq[1499]],
                    alt: vec![seq[1499]],
                },
                SampleSpan { lo: 1499, hi: 1500 },
            )])
        );
    }

    #[test]
    fn span_reverse_sample() {
        let reference = syn_reference();
        let ref_seq = &reference.contigs()[0].seq;
        let mutated = mutate(ref_seq, &[3050]);
        let sample = reverse_complement(&mutated);
        let n = sample.len();
        let refs = refset(Strand::Canonical);
        let pos = RefPositions::<u64>::build(&reference, 15, Strand::Canonical).unwrap();
        let scan = find_runs_all_exclusive(&sample, 15, Strand::Canonical, &refs);

        assert_eq!(scan.runs.len(), 1);
        assert_eq!(
            extract_spanned_events(&sample, &scan.runs[0], 15, &reference, &pos),
            SpannedOutcome::Events(vec![(
                Event {
                    contig: 0,
                    pos: 3049,
                    reference: b"A".to_vec(),
                    alt: b"C".to_vec(),
                },
                SampleSpan {
                    lo: n - 3050,
                    hi: n - 3049,
                },
            )])
        );
    }

    #[test]
    fn span_deletion() {
        let reference = syn_reference();
        let ref_seq = &reference.contigs()[0].seq;
        let mut seq = ref_seq[..1500].to_vec();
        seq.extend_from_slice(&ref_seq[1549..]);
        let refs = refset(Strand::Stranded);
        let pos = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
        let scan = find_runs_all_exclusive(&seq, 15, Strand::Stranded, &refs);

        assert_eq!(scan.runs.len(), 1);
        let outcome = extract_spanned_events(&seq, &scan.runs[0], 15, &reference, &pos);
        let SpannedOutcome::Events(evs) = outcome else {
            panic!("expected events");
        };
        assert_eq!(evs.len(), 1);
        assert_eq!(evs[0].1.lo, evs[0].1.hi);
        assert_eq!(evs[0].1.lo, 1500);
    }

    #[test]
    fn span_insertion() {
        let reference = syn_reference();
        let ref_seq = &reference.contigs()[0].seq;
        let mut seq = ref_seq[..1500].to_vec();
        seq.extend_from_slice(b"TTGCA");
        seq.extend_from_slice(&ref_seq[1500..]);
        let refs = refset(Strand::Stranded);
        let pos = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
        let scan = find_runs_all_exclusive(&seq, 15, Strand::Stranded, &refs);

        assert_eq!(scan.runs.len(), 1);
        let outcome = extract_spanned_events(&seq, &scan.runs[0], 15, &reference, &pos);
        let SpannedOutcome::Events(evs) = outcome else {
            panic!("expected events");
        };
        assert_eq!(evs.len(), 1);
        assert!(evs[0].0.alt.len() > evs[0].0.reference.len());
        assert_eq!(evs[0].1, SampleSpan { lo: 1500, hi: 1505 });
    }

    fn exclusive_of_seq(seq: &[u8], k: usize, refs: &RefSet<u64>) -> Vec<u64> {
        let mut kmers: Vec<u64> = KmerIter::<u64>::new(seq, k, false)
            .map(|(_, x)| x)
            .filter(|&x| !refs.contains(x))
            .collect();
        kmers.sort_unstable();
        kmers.dedup();
        kmers
    }

    #[test]
    fn hitchhiker_kept_uncovered() {
        let reference = syn_reference();
        let ref_seq = &reference.contigs()[0].seq;
        let refs = refset(Strand::Stranded);
        let pos = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
        let lineage = mutate(ref_seq, &[1500]);
        let hitch = mutate(ref_seq, &[1500, 1508]);
        let exclusive = exclusive_of_seq(&lineage, 15, &refs);
        let ctx = CallContext {
            reference: &reference,
            refset: &refs,
            positions: &pos,
            exclusive: &exclusive,
            k: 15,
            strand: Strand::Stranded,
        };

        let hitch_calls = call_sample(&ctx, &[&hitch]);
        assert_eq!(hitch_calls.events.len(), 2);
        assert_eq!(hitch_calls.events[0].0.pos, 1499);
        assert_eq!(hitch_calls.events[0].1.len(), 8);
        assert_eq!(hitch_calls.events[1].0.pos, 1507);
        assert!(hitch_calls.events[1].1.is_empty());
        assert_eq!(hitch_calls.stats.uncovered_events, 1);

        let lineage_calls = call_sample(&ctx, &[&lineage]);
        assert_eq!(lineage_calls.events.len(), 1);
        assert_eq!(lineage_calls.events[0].1.len(), 15);
        assert_eq!(lineage_calls.stats.uncovered_events, 0);
    }

    #[test]
    fn passive_run_adds_carrier() {
        let reference = syn_reference();
        let ref_seq = &reference.contigs()[0].seq;
        let refs = refset(Strand::Stranded);
        let pos = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
        let a = mutate(ref_seq, &[1500]);
        let b = mutate(ref_seq, &[1497, 1500, 1503]);
        let exclusive = exclusive_of_seq(&a, 15, &refs);
        let ctx = CallContext {
            reference: &reference,
            refset: &refs,
            positions: &pos,
            exclusive: &exclusive,
            k: 15,
            strand: Strand::Stranded,
        };

        let b_calls = call_sample(&ctx, &[&b]);
        assert!(b_calls.events.is_empty());
        let passive_pos: Vec<u32> = b_calls.passive.iter().map(|e| e.pos).collect();
        assert_eq!(passive_pos, vec![1496, 1499, 1502]);

        let a_calls = call_sample(&ctx, &[&a]);
        let calls = aggregate(vec![("a".into(), a_calls), ("b".into(), b_calls)]);
        assert_eq!(calls.events.len(), 1);
        assert_eq!(calls.events[0].event.pos, 1499);
        assert_eq!(calls.events[0].samples, vec![0, 1]);
        assert_eq!(calls.events[0].aligned, vec![1]);
        assert!(calls.uncovered.is_empty());
    }

    #[test]
    fn on_demand_matches_with_passive_runs() {
        let reference = syn_reference();
        let ref_seq = &reference.contigs()[0].seq;
        let refs = refset(Strand::Stranded);
        let pos = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
        let a = mutate(ref_seq, &[1500]);
        let b = mutate(ref_seq, &[1497, 1500, 1503]);
        let exclusive = exclusive_of_seq(&a, 15, &refs);
        let ctx = CallContext {
            reference: &reference,
            refset: &refs,
            positions: &pos,
            exclusive: &exclusive,
            k: 15,
            strand: Strand::Stranded,
        };
        let samples = vec![("a".to_string(), vec![a]), ("b".to_string(), vec![b])];
        let full = call_class(&ctx, &samples);
        let res = call_class_on_demand(
            &reference,
            &refs,
            &exclusive,
            15,
            Strand::Stranded,
            &samples,
        );
        let (od, _) = res.unwrap();
        assert_eq!(od, full);
        assert_eq!(od.events[0].samples, vec![0, 1]);
    }

    #[test]
    fn two_snps_both_covered() {
        let reference = syn_reference();
        let ref_seq = &reference.contigs()[0].seq;
        let refs = refset(Strand::Stranded);
        let pos = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
        let seq = mutate(ref_seq, &[1500, 1505]);
        let exclusive = exclusive_of_seq(&seq, 15, &refs);
        let ctx = CallContext {
            reference: &reference,
            refset: &refs,
            positions: &pos,
            exclusive: &exclusive,
            k: 15,
            strand: Strand::Stranded,
        };

        let calls = call_sample(&ctx, &[&seq]);
        assert_eq!(calls.events.len(), 2);
        assert_eq!(calls.events[0].0.pos, 1499);
        assert_eq!(calls.events[1].0.pos, 1504);
        assert_eq!(calls.stats.uncovered_events, 0);
    }

    #[test]
    fn on_demand_chunk_sizes() {
        for (fixture, strand, samples) in [
            (
                "syn_snp",
                Strand::Stranded,
                record_samples("syn_snp/variant.fasta"),
            ),
            (
                "syn_multi",
                Strand::Canonical,
                multi_samples("syn_multi/samples"),
            ),
            (
                "syn_indel",
                Strand::Stranded,
                record_samples("syn_indel/variant.fasta"),
            ),
        ] {
            let ref_path = data(&format!("{fixture}/reference.fasta"));
            let (reference, refset, _, exclusive) = syn_exclusive(&ref_path, strand, &samples);
            let res = call_class_on_demand(&reference, &refset, &exclusive, 15, strand, &samples);
            let expected = res.unwrap();
            for c in [1, 2, 3] {
                let res = on_demand_chunked(
                    &reference, &refset, &exclusive, 15, strand, &samples, None, true, c,
                );
                let res = res.unwrap();
                assert_eq!((res.calls.unwrap(), res.rescue.n_stored), expected);
            }
        }
    }

    #[test]
    fn on_demand_input_order() {
        let mut samples = record_samples("syn_snp/variant.fasta");
        let ref_path = data("syn_snp/reference.fasta");
        let (reference, refset, _, exclusive) =
            syn_exclusive(&ref_path, Strand::Stranded, &samples);
        let res = call_class_on_demand(
            &reference,
            &refset,
            &exclusive,
            15,
            Strand::Stranded,
            &samples,
        );
        let (expected, _) = res.unwrap();
        samples.reverse();
        let res = call_class_on_demand(
            &reference,
            &refset,
            &exclusive,
            15,
            Strand::Stranded,
            &samples,
        );
        let (reversed, _) = res.unwrap();
        assert_eq!(reversed, expected);
    }

    #[test]
    fn slice_source_chunks() {
        let samples: Vec<Sample> = (0..5)
            .map(|i| (format!("s{i}"), vec![b"ACGT".to_vec()]))
            .collect();
        let mut lengths = Vec::new();
        samples
            .for_each_chunk(2, &mut |chunk| {
                lengths.push(chunk.len());
                Ok(())
            })
            .unwrap();
        assert_eq!(lengths, vec![2, 2, 1]);

        let mut seen = 0usize;
        let err = samples
            .for_each_chunk(2, &mut |_| {
                seen += 1;
                if seen == 2 {
                    return Err(GramepError::Internal("stop".into()));
                }
                Ok(())
            })
            .unwrap_err();
        assert!(matches!(err, GramepError::Internal(msg) if msg == "stop"));
        assert_eq!(seen, 2);
    }

    #[test]
    fn on_demand_changed_source() {
        struct ShrinkingSource {
            samples: Vec<Sample>,
            calls: std::cell::Cell<usize>,
        }

        impl SampleSource for ShrinkingSource {
            fn for_each_chunk(
                &self,
                chunk: usize,
                f: &mut dyn FnMut(&[Sample]) -> Result<(), GramepError>,
            ) -> Result<(), GramepError> {
                let n = self.calls.get();
                self.calls.set(n + 1);
                let slice = if n == 0 {
                    self.samples.as_slice()
                } else {
                    &self.samples[..self.samples.len().saturating_sub(1)]
                };
                slice.for_each_chunk(chunk, f)
            }
        }

        let samples = record_samples("syn_snp/variant.fasta");
        let ref_path = data("syn_snp/reference.fasta");
        let (reference, refset, _, exclusive) =
            syn_exclusive(&ref_path, Strand::Stranded, &samples);
        let source = ShrinkingSource {
            samples,
            calls: std::cell::Cell::new(0),
        };
        let res = call_class_on_demand(
            &reference,
            &refset,
            &exclusive,
            15,
            Strand::Stranded,
            &source,
        );
        assert!(matches!(res, Err(GramepError::Internal(_))));
    }

    fn callable_samples(
        n_masked: usize,
        n_clean_carriers: usize,
        n_clean_ref: usize,
    ) -> Vec<(String, Vec<Vec<u8>>)> {
        let reference = syn_reference();
        let ref_seq = &reference.contigs()[0].seq;
        let carrier = mutate(ref_seq, &[1500]);
        let mut masked = carrier.clone();
        masked[1492] = b'N';
        masked[1506] = b'N';
        let mut out = Vec::new();
        let mut idx = 0usize;
        for _ in 0..n_masked {
            out.push((format!("s{idx:02}"), vec![masked.clone()]));
            idx += 1;
        }
        for _ in 0..n_clean_carriers {
            out.push((format!("s{idx:02}"), vec![carrier.clone()]));
            idx += 1;
        }
        for _ in 0..n_clean_ref {
            out.push((format!("s{idx:02}"), vec![ref_seq.clone()]));
            idx += 1;
        }
        out
    }

    fn candidates_of<'a>(
        samples: &'a [(String, Vec<Vec<u8>>)],
        refs: &'a RefSet<u64>,
        t: u64,
    ) -> impl FnMut(u64) -> Result<Vec<(u64, u64)>, GramepError> + 'a {
        move |min_count| {
            let mut acc = Accumulator::new();
            for (_, contigs) in samples {
                let slices: Vec<&[u8]> = contigs.iter().map(Vec::as_slice).collect();
                let sk = sample_kmers::<u64>(&slices, 15, Strand::Stranded, Ambiguous::SkipKmer);
                acc.add_sample(&sk);
            }
            let out: Vec<(u64, u64)> = acc
                .entries()
                .iter()
                .copied()
                .filter(|&(kmer, prev, _)| {
                    let prev_u64 = u64::from(prev);
                    !refs.contains(kmer) && prev_u64 >= min_count && prev_u64 < t
                })
                .map(|(kmer, prev, _)| (kmer, u64::from(prev)))
                .collect();
            Ok(out)
        }
    }

    #[test]
    fn callable_rule_rescues_masked_locus() {
        let samples = callable_samples(7, 3, 0);
        let reference = syn_reference();
        let refs = refset(Strand::Stranded);
        let mut candidates = candidates_of(&samples, &refs, 10);
        let rule = CallableRule {
            threshold: 10,
            n_samples: 10,
            candidates: &mut candidates,
            pool_positions: &[],
            pool_kmers: &[],
        };
        let res = call_class_rescued(&reference, &refs, &[], 15, Strand::Stranded, &samples, rule);
        let res = res.unwrap();
        assert_eq!(res.max_ambiguous, 7);
        assert_eq!(res.rescued.len(), 15);
        assert!(res.rescued.iter().all(|&(_, prev)| prev == 3));
        assert_eq!(res.calls.events.len(), 1);
        assert_eq!(res.calls.events[0].event.pos, 1499);
        assert_eq!(res.calls.events[0].samples, vec![7, 8, 9]);

        let pos = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
        let rescued_keys: Vec<u64> = res.rescued.iter().map(|&(kmer, _)| kmer).collect();
        let ctx = CallContext {
            reference: &reference,
            refset: &refs,
            positions: &pos,
            exclusive: &rescued_keys,
            k: 15,
            strand: Strand::Stranded,
        };
        assert_eq!(res.calls, call_class(&ctx, &samples));
    }

    #[test]
    fn callable_rule_needs_enough_carriers() {
        let samples = callable_samples(7, 2, 1);
        let reference = syn_reference();
        let refs = refset(Strand::Stranded);
        let mut candidates = candidates_of(&samples, &refs, 10);
        let rule = CallableRule {
            threshold: 10,
            n_samples: 10,
            candidates: &mut candidates,
            pool_positions: &[],
            pool_kmers: &[],
        };
        let res = call_class_rescued(&reference, &refs, &[], 15, Strand::Stranded, &samples, rule);
        let res = res.unwrap();
        assert_eq!(res.max_ambiguous, 7);
        assert!(res.rescued.is_empty());
        assert!(res.calls.events.is_empty());
    }

    #[test]
    fn callable_rule_skips_without_ambiguity() {
        let samples = callable_samples(0, 10, 0);
        let reference = syn_reference();
        let refs = refset(Strand::Stranded);
        let called = std::cell::Cell::new(0usize);
        let mut candidates = |_: u64| {
            called.set(called.get() + 1);
            Ok(Vec::new())
        };
        let rule = CallableRule {
            threshold: 11,
            n_samples: 10,
            candidates: &mut candidates,
            pool_positions: &[],
            pool_kmers: &[],
        };
        let res = call_class_rescued(&reference, &refs, &[], 15, Strand::Stranded, &samples, rule);
        let res = res.unwrap();
        assert_eq!(called.get(), 0);
        assert_eq!(res.max_ambiguous, 0);
        assert!(res.rescued.is_empty());
    }

    #[test]
    fn rescued_without_rule_equals_on_demand() {
        let samples = record_samples("syn_snp/variant.fasta");
        let ref_path = data("syn_snp/reference.fasta");
        let (reference, refset, positions, exclusive) =
            syn_exclusive(&ref_path, Strand::Stranded, &samples);
        let ctx = CallContext {
            reference: &reference,
            refset: &refset,
            positions: &positions,
            exclusive: &exclusive,
            k: 15,
            strand: Strand::Stranded,
        };
        let full = call_class(&ctx, &samples);
        let on_demand = call_class_on_demand(
            &reference,
            &refset,
            &exclusive,
            15,
            Strand::Stranded,
            &samples,
        );
        let on_demand = on_demand.unwrap();
        let no_rule = on_demand_chunked(
            &reference,
            &refset,
            &exclusive,
            15,
            Strand::Stranded,
            &samples,
            None,
            true,
            CALL_CHUNK,
        );
        let no_rule = no_rule.unwrap();
        assert_eq!((no_rule.calls.unwrap(), no_rule.rescue.n_stored), on_demand);
        assert_eq!(on_demand.0, full);
        assert!(no_rule.rescue.rescued.is_empty());
        assert_eq!(no_rule.rescue.max_ambiguous, 0);
        assert!(no_rule.rescue.masks.is_empty());
    }

    #[test]
    fn rescue_masks_mark_pooled_blockers() {
        let samples = callable_samples(7, 3, 0);
        let reference = syn_reference();
        let refs = refset(Strand::Stranded);
        let mut candidates = candidates_of(&samples, &refs, 10);
        let rule = CallableRule {
            threshold: 10,
            n_samples: 10,
            candidates: &mut candidates,
            pool_positions: &[],
            pool_kmers: &[],
        };
        let res0 = call_class_rescued(&reference, &refs, &[], 15, Strand::Stranded, &samples, rule);
        let res0 = res0.unwrap();
        assert!(res0.masks.is_empty());
        let pool_kmers: Vec<u64> = res0.rescued.iter().map(|&(kmer, _)| kmer).collect();
        assert_eq!(pool_kmers.len(), 15);

        let mut candidates = candidates_of(&samples, &refs, 10);
        let rule = CallableRule {
            threshold: 10,
            n_samples: 10,
            candidates: &mut candidates,
            pool_positions: &[0, 7, 1],
            pool_kmers: &pool_kmers,
        };
        let res = call_class_rescued(&reference, &refs, &[], 15, Strand::Stranded, &samples, rule);
        let res = res.unwrap();
        assert_eq!(res.calls, res0.calls);
        assert_eq!(res.rescued, res0.rescued);
        let expected_masks: Vec<(u64, u128)> = pool_kmers.iter().map(|&k| (k, 0b101)).collect();
        assert_eq!(res.masks, expected_masks);
    }

    #[test]
    fn rescue_class_matches_call_class_rescued() {
        let samples = callable_samples(7, 3, 0);
        let reference = syn_reference();
        let refs = refset(Strand::Stranded);
        let mut candidates = candidates_of(&samples, &refs, 10);
        let rule = CallableRule {
            threshold: 10,
            n_samples: 10,
            candidates: &mut candidates,
            pool_positions: &[],
            pool_kmers: &[],
        };
        let res0 = call_class_rescued(&reference, &refs, &[], 15, Strand::Stranded, &samples, rule);
        let res0 = res0.unwrap();
        let pool_kmers: Vec<u64> = res0.rescued.iter().map(|&(kmer, _)| kmer).collect();

        let mut candidates = candidates_of(&samples, &refs, 10);
        let rule = CallableRule {
            threshold: 10,
            n_samples: 10,
            candidates: &mut candidates,
            pool_positions: &[0, 7, 1],
            pool_kmers: &pool_kmers,
        };
        let full = call_class_rescued(&reference, &refs, &[], 15, Strand::Stranded, &samples, rule);
        let full = full.unwrap();

        let mut candidates = candidates_of(&samples, &refs, 10);
        let rule = CallableRule {
            threshold: 10,
            n_samples: 10,
            candidates: &mut candidates,
            pool_positions: &[0, 7, 1],
            pool_kmers: &pool_kmers,
        };
        let only = rescue_class(&reference, &refs, &[], 15, Strand::Stranded, &samples, rule);
        let only = only.unwrap();

        assert_eq!(only.n_stored, full.n_stored);
        assert_eq!(only.rescued, full.rescued);
        assert_eq!(only.max_ambiguous, full.max_ambiguous);
        assert_eq!(only.masks, full.masks);
    }

    #[test]
    fn rule_rejects_more_than_128_pool_positions() {
        let samples = callable_samples(0, 1, 0);
        let reference = syn_reference();
        let refs = refset(Strand::Stranded);
        let pool_positions: Vec<u64> = (0..129).collect();
        let mut candidates = |_: u64| Ok(Vec::new());
        let rule = CallableRule {
            threshold: 1,
            n_samples: 1,
            candidates: &mut candidates,
            pool_positions: &pool_positions,
            pool_kmers: &[],
        };
        let res = call_class_rescued(&reference, &refs, &[], 15, Strand::Stranded, &samples, rule);
        assert!(matches!(res, Err(GramepError::Internal(_))));
    }

    #[test]
    fn masks_need_ambiguous_bases() {
        let samples = callable_samples(0, 10, 0);
        let reference = syn_reference();
        let refs = refset(Strand::Stranded);
        let mut snp_candidates = candidates_of(&samples, &refs, 11);
        let pool_kmers: Vec<u64> = snp_candidates(10)
            .unwrap()
            .into_iter()
            .map(|(kmer, _)| kmer)
            .collect();
        assert!(!pool_kmers.is_empty());

        let called = std::cell::Cell::new(0usize);
        let mut candidates = |_: u64| {
            called.set(called.get() + 1);
            Ok(Vec::new())
        };
        let rule = CallableRule {
            threshold: 10,
            n_samples: 10,
            candidates: &mut candidates,
            pool_positions: &[0, 1],
            pool_kmers: &pool_kmers,
        };
        let res = call_class_rescued(&reference, &refs, &[], 15, Strand::Stranded, &samples, rule);
        let res = res.unwrap();
        assert_eq!(called.get(), 0);
        assert_eq!(res.max_ambiguous, 0);
        assert!(res.masks.is_empty());
        assert!(res.rescued.is_empty());
    }
}
