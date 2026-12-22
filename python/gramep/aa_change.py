"""Compute amino-acid changes for called mutations in CDS features."""

import csv
import gzip
from bisect import bisect_left, bisect_right
from dataclasses import dataclass
from pathlib import Path
from urllib.parse import unquote

_COMPLEMENT = str.maketrans('ACGT', 'TGCA')

_CODON_TABLE: dict[str, str] = {
    'TTT': 'F',
    'TTC': 'F',
    'TTA': 'L',
    'TTG': 'L',
    'TCT': 'S',
    'TCC': 'S',
    'TCA': 'S',
    'TCG': 'S',
    'TAT': 'Y',
    'TAC': 'Y',
    'TAA': '*',
    'TAG': '*',
    'TGT': 'C',
    'TGC': 'C',
    'TGA': '*',
    'TGG': 'W',
    'CTT': 'L',
    'CTC': 'L',
    'CTA': 'L',
    'CTG': 'L',
    'CCT': 'P',
    'CCC': 'P',
    'CCA': 'P',
    'CCG': 'P',
    'CAT': 'H',
    'CAC': 'H',
    'CAA': 'Q',
    'CAG': 'Q',
    'CGT': 'R',
    'CGC': 'R',
    'CGA': 'R',
    'CGG': 'R',
    'ATT': 'I',
    'ATC': 'I',
    'ATA': 'I',
    'ATG': 'M',
    'ACT': 'T',
    'ACC': 'T',
    'ACA': 'T',
    'ACG': 'T',
    'AAT': 'N',
    'AAC': 'N',
    'AAA': 'K',
    'AAG': 'K',
    'AGT': 'S',
    'AGC': 'S',
    'AGA': 'R',
    'AGG': 'R',
    'GTT': 'V',
    'GTC': 'V',
    'GTA': 'V',
    'GTG': 'V',
    'GCT': 'A',
    'GCC': 'A',
    'GCA': 'A',
    'GCG': 'A',
    'GAT': 'D',
    'GAC': 'D',
    'GAA': 'E',
    'GAG': 'E',
    'GGT': 'G',
    'GGC': 'G',
    'GGA': 'G',
    'GGG': 'G',
}


GENE_KINDS = ('gene', 'pseudogene', 'ncRNA_gene')


@dataclass(frozen=True)
class GffRecord:
    seqid: str
    kind: str
    start: int
    end: int
    strand: str
    phase: str
    attrs: dict[str, str]


@dataclass(frozen=True)
class Transcript:
    name: str
    contig: str
    strand: str
    segments: tuple[tuple[int, int], ...]
    phase: int


@dataclass(frozen=True)
class _IndexedTranscript:
    order: int
    lo: int
    hi: int
    transcript: Transcript


@dataclass(frozen=True)
class _ContigIndex:
    items: list[_IndexedTranscript]
    los: list[int]
    max_span: int


@dataclass
class _TranscriptData:
    strand: str
    seq: str
    protein: str
    n_codons: int
    pos_to_idx: dict[int, list[int]]
    codon_subs: dict[tuple[int, frozenset[str]], list[tuple[int, str]]]


@dataclass(frozen=True)
class _NormalizedEvent:
    kind: str
    contig: str
    start: int
    dele: str
    ins: str
    p_min: int
    p_max: int
    carrier: frozenset[str]


def _parse_attributes(raw: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    for item in raw.split(';'):
        item = item.strip()
        if not item or '=' not in item:
            continue
        key, val = item.split('=', 1)
        if key not in attrs:
            attrs[key] = unquote(val)
    return attrs


def _own_label(attrs: dict[str, str]) -> str:
    for key in ('gene', 'Name', 'locus_tag'):
        val = attrs.get(key, '')
        if val:
            return val
    return ''


def _first_parent(attrs: dict[str, str]) -> str:
    raw = attrs.get('Parent', '')
    if not raw:
        return ''
    return raw.split(',', 1)[0]


def _find_parent_gene(
    attrs: dict[str, str],
    records: list[GffRecord],
    by_id: dict[str, int],
) -> str:
    parent = _first_parent(attrs)
    for _ in range(16):
        if not parent:
            return ''
        idx = by_id.get(parent)
        if idx is None:
            return ''
        rec = records[idx]
        if rec.kind in GENE_KINDS:
            label = _own_label(rec.attrs)
            if label:
                return label
        parent = _first_parent(rec.attrs)
    return ''


def read_gff(gff_path: Path) -> list[GffRecord]:
    """Read GFF3 records in file order, stopping at ``##FASTA``."""
    path = Path(gff_path)
    records: list[GffRecord] = []
    with path.open('r', encoding='utf-8') as fh:
        for raw_line in fh:
            line = raw_line.rstrip('\r\n')
            if line == '##FASTA':
                break
            if not line or line.startswith('#'):
                continue
            fields = line.split('\t')
            if len(fields) < 9:
                continue
            try:
                start = int(fields[3])
                end = int(fields[4])
            except ValueError:
                continue
            if start < 1 or end < start:
                continue
            records.append(
                GffRecord(
                    seqid=fields[0],
                    kind=fields[2],
                    start=start,
                    end=end,
                    strand=fields[6],
                    phase=fields[7],
                    attrs=_parse_attributes(fields[8]),
                )
            )
    return records


def feature_labels(records: list[GffRecord]) -> list[str]:
    """Return one gene label per GFF3 record, never using ID."""
    by_id: dict[str, int] = {}
    for idx, rec in enumerate(records):
        rec_id = rec.attrs.get('ID', '')
        if rec_id and rec_id not in by_id:
            by_id[rec_id] = idx
    labels: list[str] = []
    for rec in records:
        gene = rec.attrs.get('gene', '')
        if gene:
            labels.append(gene)
            continue
        parent_label = _find_parent_gene(rec.attrs, records, by_id)
        if parent_label:
            labels.append(parent_label)
            continue
        name = rec.attrs.get('Name', '')
        if name:
            labels.append(name)
            continue
        labels.append(rec.attrs.get('locus_tag', ''))
    return labels


def _parse_phase(raw: str) -> int:
    try:
        val = int(raw)
    except ValueError:
        return 0
    return val if val in (0, 1, 2) else 0


def read_transcripts(gff_path: Path) -> list[Transcript]:
    """Read CDS transcripts from a GFF3 file in first-seen order."""
    records = read_gff(gff_path)
    labels = feature_labels(records)
    groups: dict[
        tuple[str, str, str, str],
        tuple[str, str, str, list[tuple[int, int, int]]],
    ] = {}
    for rec_no, (rec, label) in enumerate(zip(records, labels), start=1):
        if rec.kind != 'CDS':
            continue
        seqid = rec.seqid
        strand = '-' if rec.strand == '-' else '+'
        phase = _parse_phase(rec.phase)
        attrs = rec.attrs
        if attrs.get('ID'):
            key = (seqid, strand, 'ID', attrs['ID'])
        elif attrs.get('Parent'):
            key = (seqid, strand, 'Parent', attrs['Parent'])
        else:
            key = (seqid, strand, 'line', str(rec_no))
        if key not in groups:
            name = label or 'CDS'
            groups[key] = (name, seqid, strand, [])
        groups[key][3].append((rec.start, rec.end, phase))
    transcripts: list[Transcript] = []
    for name, seqid, strand, raw_segs in groups.values():
        raw_segs.sort(key=lambda s: (s[0], s[1]), reverse=(strand == '-'))
        phase = raw_segs[0][2]
        segments = tuple((s, e) for s, e, _ in raw_segs)
        transcripts.append(
            Transcript(
                name=name,
                contig=seqid,
                strand=strand,
                segments=segments,
                phase=phase,
            )
        )
    return transcripts


def read_sequences(fasta_path: Path, names: set[str]) -> dict[str, str]:
    """Read selected upper-cased FASTA records from a plain or gzip file."""
    if not names:
        return {}
    path = Path(fasta_path)
    with path.open('rb') as raw:
        magic = raw.read(2)
    opener = (
        gzip.open(path, 'rt', encoding='utf-8')
        if magic == b'\x1f\x8b'
        else path.open('r', encoding='utf-8')
    )
    sequences: dict[str, str] = {}
    current_name: str | None = None
    chunks: list[str] = []
    with opener as fh:
        for line in fh:
            if line.startswith('>'):
                if current_name is not None:
                    sequences[current_name] = ''.join(chunks).upper()
                header = line[1:].rstrip('\r\n')
                parts = header.split(None, 1)
                name = parts[0] if parts else ''
                if name in names:
                    current_name = name
                    chunks = []
                else:
                    current_name = None
                    chunks = []
            elif current_name is not None:
                chunks.append(line.strip())
    if current_name is not None:
        sequences[current_name] = ''.join(chunks).upper()
    return sequences


def _translate(nuc: str) -> str:
    return ''.join(
        _CODON_TABLE.get(nuc[i : i + 3], 'X') for i in range(0, len(nuc), 3)
    )


def _revcomp(nuc: str) -> str:
    return nuc.translate(_COMPLEMENT)[::-1]


def _common_prefix_len(a: str, b: str) -> int:
    n = min(len(a), len(b))
    i = 0
    while i < n and a[i] == b[i]:
        i += 1
    return i


def _common_suffix_len(a: str, b: str) -> int:
    n = min(len(a), len(b))
    i = 0
    while i < n and a[-1 - i] == b[-1 - i]:
        i += 1
    return i


def _build_index(
    transcripts: list[Transcript],
    allowed_contigs: set[str] | None = None,
) -> dict[str, _ContigIndex]:
    grouped: dict[str, list[_IndexedTranscript]] = {}
    for order, tr in enumerate(transcripts):
        if allowed_contigs is not None and tr.contig not in allowed_contigs:
            continue
        if not tr.segments:
            continue
        lo = min(s for s, _ in tr.segments)
        hi = max(e for _, e in tr.segments)
        grouped.setdefault(tr.contig, []).append(
            _IndexedTranscript(order=order, lo=lo, hi=hi, transcript=tr)
        )
    index: dict[str, _ContigIndex] = {}
    for contig, items in grouped.items():
        items.sort(key=lambda it: it.lo)
        los = [it.lo for it in items]
        max_span = max(it.hi - it.lo for it in items)
        index[contig] = _ContigIndex(items=items, los=los, max_span=max_span)
    return index


def _candidates(
    contig_index: dict[str, _ContigIndex],
    contig: str,
    p_min: int,
    p_max: int,
) -> list[_IndexedTranscript]:
    entry = contig_index.get(contig)
    if entry is None:
        return []
    left = bisect_left(entry.los, p_min - entry.max_span)
    right = bisect_right(entry.los, p_max)
    hits = [
        it
        for it in entry.items[left:right]
        if it.lo <= p_max and it.hi >= p_min
    ]
    hits.sort(key=lambda it: it.order)
    return hits


def _build_transcript_data(
    tr: Transcript, contig_seq: str
) -> _TranscriptData | None:
    positions: list[int] = []
    if tr.strand == '-':
        for start, end in tr.segments:
            positions.extend(range(end, start - 1, -1))
    else:
        for start, end in tr.segments:
            positions.extend(range(start, end + 1))
    if tr.phase >= len(positions):
        return None
    n_codons = (len(positions) - tr.phase) // 3
    if n_codons <= 0:
        return None
    coding = positions[tr.phase : tr.phase + 3 * n_codons]
    seq_len = len(contig_seq)
    if any(p < 1 or p > seq_len for p in coding):
        return None
    bases = ''.join(contig_seq[p - 1] for p in coding).upper()
    if tr.strand == '-':
        bases = bases.translate(_COMPLEMENT)
    pos_to_idx: dict[int, list[int]] = {}
    for j, p in enumerate(coding):
        pos_to_idx.setdefault(p, []).append(j)
    return _TranscriptData(
        strand=tr.strand,
        seq=bases,
        protein=_translate(bases),
        n_codons=n_codons,
        pos_to_idx=pos_to_idx,
        codon_subs={},
    )


def _normalize_event(
    event: dict[str, str],
    carriers: dict[tuple[str, int, str, str], frozenset[str]],
) -> _NormalizedEvent | None:
    contig = event['contig']
    try:
        pos = int(event['pos'])
    except ValueError:
        return None
    ref = event['ref'].upper()
    alt = event['alt'].upper()
    k = _common_prefix_len(ref, alt)
    start = pos + k
    dele = ref[k:]
    ins = alt[k:]
    if len(dele) == 1 and len(ins) == 1:
        kind = 'sub'
        p_min = start
        p_max = start
    elif not ins and dele:
        kind = 'del'
        p_min = start
        p_max = start + len(dele) - 1
    elif not dele and ins:
        kind = 'ins'
        p_min = start - 1
        p_max = start
    else:
        return None
    raw_carrier = carriers.get((contig, pos, event['ref'], event['alt']))
    carrier = frozenset(raw_carrier) if raw_carrier else frozenset()
    return _NormalizedEvent(
        kind=kind,
        contig=contig,
        start=start,
        dele=dele,
        ins=ins,
        p_min=p_min,
        p_max=p_max,
        carrier=carrier,
    )


def _frameshift(data: _TranscriptData, a: int) -> str | None:
    c = a // 3
    if c >= data.n_codons:
        return None
    return f'{data.protein[c]}{c + 1}fs'


def _format_comparison(
    data: _TranscriptData,
    kind: str,
    c0: int,
    lr: str,
    la: str,
    own: list[int] | None = None,
) -> str | None:
    ar = _translate(lr)
    aa = _translate(la)
    p = _common_prefix_len(ar, aa)
    s = _common_suffix_len(ar[p:], aa[p:])
    rr = ar[p : len(ar) - s]
    ra = aa[p : len(aa) - s]
    q = c0 + 1 + p
    if not rr and not ra:
        if kind == 'sub' and own:
            c = min(own) // 3
            return f'{data.protein[c]}{c + 1}{data.protein[c]}'
        return None
    if len(rr) == 1 and len(ra) == 1:
        return f'{rr}{q}{ra}'
    if not ra:
        if len(rr) == 1:
            return f'{rr}{q}del'
        return f'{rr[0]}{q}_{rr[-1]}{q + len(rr) - 1}del'
    if not rr:
        if q - 1 < 1 or q > data.n_codons:
            return None
        return f'{data.protein[q - 2]}{q - 1}_{data.protein[q - 1]}{q}ins{ra}'
    if len(rr) == 1:
        return f'{rr}{q}delins{ra}'
    return f'{rr[0]}{q}_{rr[-1]}{q + len(rr) - 1}delins{ra}'


def _event_change(ev: _NormalizedEvent, data: _TranscriptData) -> str | None:
    if ev.kind == 'sub':
        own = data.pos_to_idx.get(ev.start)
        if not own:
            return None
        new_base = (
            ev.ins if data.strand == '+' else ev.ins.translate(_COMPLEMENT)
        )
        changes = {j: new_base for j in own}
        if ev.carrier:
            for codon in {j // 3 for j in own}:
                for j, base in data.codon_subs.get((codon, ev.carrier), ()):
                    changes[j] = base
        c0 = min(changes) // 3
        c1 = max(changes) // 3
        lr = data.seq[3 * c0 : 3 * c1 + 3]
        la_chars = list(lr)
        for j, base in changes.items():
            la_chars[j - 3 * c0] = base
        la = ''.join(la_chars)
        return _format_comparison(data, ev.kind, c0, lr, la, own=own)
    if ev.kind == 'del':
        d = len(ev.dele)
        lists = [
            data.pos_to_idx.get(p, []) for p in range(ev.start, ev.start + d)
        ]
        if any(len(lst) != 1 for lst in lists):
            return None
        indices = [lst[0] for lst in lists]
        a = min(indices)
        if sorted(indices) != list(range(a, a + d)):
            return None
        if d % 3 != 0:
            return _frameshift(data, a)
        c0 = a // 3
        c1 = (a + d - 1) // 3
        if c1 >= data.n_codons:
            return None
        lr = data.seq[3 * c0 : 3 * c1 + 3]
        la = data.seq[3 * c0 : a] + data.seq[a + d : 3 * c1 + 3]
        return _format_comparison(data, ev.kind, c0, lr, la)
    i1 = data.pos_to_idx.get(ev.start - 1, [])
    i2 = data.pos_to_idx.get(ev.start, [])
    if len(i1) != 1 or len(i2) != 1 or abs(i1[0] - i2[0]) != 1:
        return None
    a = max(i1[0], i2[0])
    if len(ev.ins) % 3 != 0:
        return _frameshift(data, a)
    c0 = a // 3
    if c0 >= data.n_codons:
        return None
    ins_t = ev.ins if data.strand == '+' else _revcomp(ev.ins)
    lr = data.seq[3 * c0 : 3 * c0 + 3]
    la = data.seq[3 * c0 : a] + ins_t + data.seq[a : 3 * c0 + 3]
    return _format_comparison(data, ev.kind, c0, lr, la)


def aa_changes(
    events: list[dict[str, str]],
    carriers: dict[tuple[str, int, str, str], frozenset[str]],
    transcripts: list[Transcript],
    sequences: dict[str, str],
) -> list[str]:
    """Return formatted amino-acid changes for each event."""
    if not events or not transcripts or not sequences:
        return [''] * len(events)
    contig_index = _build_index(transcripts, set(sequences))
    cache: dict[int, _TranscriptData | None] = {}
    resolved: list[
        tuple[_NormalizedEvent, list[_IndexedTranscript]] | None
    ] = []
    for event in events:
        ev = _normalize_event(event, carriers)
        if ev is None:
            resolved.append(None)
            continue
        hits = _candidates(contig_index, ev.contig, ev.p_min, ev.p_max)
        if not hits:
            resolved.append(None)
            continue
        for it in hits:
            if it.order not in cache:
                cache[it.order] = _build_transcript_data(
                    it.transcript, sequences[it.transcript.contig]
                )
            data = cache[it.order]
            if data is not None and ev.kind == 'sub' and ev.carrier:
                own = data.pos_to_idx.get(ev.start)
                if own:
                    new_base = (
                        ev.ins
                        if data.strand == '+'
                        else ev.ins.translate(_COMPLEMENT)
                    )
                    for j in own:
                        data.codon_subs.setdefault(
                            (j // 3, ev.carrier), []
                        ).append((j, new_base))
        resolved.append((ev, hits))
    results: list[str] = []
    for entry in resolved:
        if entry is None:
            results.append('')
            continue
        ev, hits = entry
        labels: list[str] = []
        seen: set[str] = set()
        for it in hits:
            data = cache.get(it.order)
            if data is None:
                continue
            change = _event_change(ev, data)
            if change:
                label = f'{it.transcript.name}:{change}'
                if label not in seen:
                    seen.add(label)
                    labels.append(label)
        results.append(';'.join(labels))
    return results


def _read_carriers(
    per_sample_path: Path,
) -> dict[tuple[str, int, str, str], frozenset[str]]:
    if not per_sample_path.is_file():
        return {}
    raw: dict[tuple[str, int, str, str], set[str]] = {}
    with per_sample_path.open('r', encoding='utf-8', newline='') as fh:
        for row in csv.DictReader(fh, delimiter='\t'):
            if row.get('support') == 'none':
                continue
            try:
                pos = int(row['pos'])
            except ValueError:
                continue
            key = (row['contig'], pos, row['ref'], row['alt'])
            raw.setdefault(key, set()).add(row['sample'])
    return {k: frozenset(v) for k, v in raw.items()}


def add_aa_column(
    class_dir: Path,
    reference_path: str | Path,
    annotation_path: str | Path | None,
) -> None:
    """Append the ``aa_change`` column to ``class_dir / 'mutations.tsv'``."""
    tsv_path = Path(class_dir) / 'mutations.tsv'
    if not tsv_path.is_file():
        return
    text = tsv_path.read_text(encoding='utf-8')
    if not text:
        return
    lines = text.split('\n')
    if lines and lines[-1] == '':
        lines.pop()
    header = lines[0]
    cols = header.split('\t')
    data_lines = lines[1:]
    if annotation_path is None or not data_lines:
        values = [''] * len(data_lines)
    else:
        events = [dict(zip(cols, line.split('\t'))) for line in data_lines]
        transcripts = read_transcripts(Path(annotation_path))
        contig_index = _build_index(transcripts)
        needed: set[str] = set()
        empty_carriers: dict[tuple[str, int, str, str], frozenset[str]] = {}
        for event in events:
            ev = _normalize_event(event, empty_carriers)
            if ev is None:
                continue
            if _candidates(contig_index, ev.contig, ev.p_min, ev.p_max):
                needed.add(ev.contig)
        sequences = read_sequences(Path(reference_path), needed)
        carriers = _read_carriers(Path(class_dir) / 'per_sample.tsv')
        values = aa_changes(events, carriers, transcripts, sequences)
    out_lines = [f'{header}\taa_change']
    for line, val in zip(data_lines, values, strict=True):
        out_lines.append(f'{line}\t{val}')
    tsv_path.write_text('\n'.join(out_lines) + '\n', encoding='utf-8')
