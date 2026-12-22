"""Static SVG and TSV figure generators for get-mutations outputs."""

import csv
import json
import re
from bisect import bisect_left
from collections.abc import Iterable, Iterator
from pathlib import Path

import matplotlib
import numpy as np
from matplotlib.collections import PatchCollection
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator, StrMethodFormatter

from gramep.aa_change import feature_labels, read_gff, read_transcripts

OKABE_ITO = (
    '#E69F00',
    '#56B4E9',
    '#009E73',
    '#F0E442',
    '#0072B2',
    '#D55E00',
    '#CC79A7',
    '#000000',
)
TYPE_COLOURS = {'SNP': '#0072B2', 'INS': '#009E73', 'DEL': '#D55E00'}
SEQUENTIAL_CMAP = LinearSegmentedColormap.from_list(
    'gramep_seq', ['#9ECAE1', '#3A7DB8', '#08306B']
)
NEUTRAL = '#8C8C8C'
TRACK_BG = '#EEEEEE'
INK = '#333333'
FIGURE_RC = {
    'font.family': 'sans-serif',
    'font.sans-serif': ['DejaVu Sans'],
    'font.size': 9,
    'axes.titlesize': 10,
    'axes.titleweight': 'bold',
    'axes.titlelocation': 'left',
    'axes.titlepad': 10,
    'axes.labelsize': 9,
    'axes.labelcolor': '#333333',
    'axes.edgecolor': '#8C8C8C',
    'axes.linewidth': 0.8,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'axes.axisbelow': True,
    'grid.color': '#E6E6E6',
    'grid.linewidth': 0.6,
    'xtick.color': '#555555',
    'ytick.color': '#555555',
    'xtick.labelsize': 8,
    'ytick.labelsize': 8,
    'xtick.major.size': 3,
    'ytick.major.size': 3,
    'legend.frameon': False,
    'legend.fontsize': 8,
    'svg.fonttype': 'none',
    'svg.hashsalt': 'gramep',
}
HIGH_WIDTH = 2.5
POSSIBLE_WIDTH = 1.0
LOLLIPOP_LIMIT = 300
LABEL_LIMIT = 60
GENE_ROWS = 3
_CONTIG_RE = re.compile(r'^##contig=<ID=([^,>]+),length=(\d+)>')
_SYNONYMOUS_RE = re.compile(r'^[^:]+:([A-Z*])\d+([A-Z*])$')
_DENSITY_FIELDS = ('contig', 'start0', 'end0', 'density_per_kb')
_LOLLIPOP_TYPE_ORDER = ('SNP', 'INS', 'DEL')


def _save(
    fig: Figure, prefix: Path, header: list[str], rows: Iterable[list]
) -> None:
    """Write `<prefix>.svg` deterministically and `<prefix>.tsv`."""
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    svg_path = prefix.with_suffix('.svg')
    with matplotlib.rc_context({'svg.hashsalt': 'gramep'}):
        fig.savefig(svg_path, format='svg', metadata={'Date': None})
    tsv_path = prefix.with_suffix('.tsv')
    with tsv_path.open('w', encoding='utf-8', newline='') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n')
        writer.writerow(header)
        writer.writerows(rows)


def _new_figure(
    width: float = 8.0, height: float = 4.5
) -> tuple[Figure, matplotlib.axes.Axes]:
    """Create a standalone Figure and single Axes without pyplot."""
    fig = Figure(figsize=(width, height), layout='constrained')
    ax = fig.add_subplot(1, 1, 1)
    return fig, ax


def _bp_axis(axis: matplotlib.axis.Axis) -> None:
    """Format axis ticks as comma-separated integer base-pair positions."""
    axis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))


def _type_colour(mut_type: str) -> str:
    """Return the Okabe-Ito colour for a mutation type."""
    return TYPE_COLOURS.get(mut_type, OKABE_ITO[0])


def nt_label(pos: int, ref: str, alt: str) -> str:
    """Format a compact nucleotide change label for a mutation."""
    if len(ref) == 1 and len(alt) == 1:
        return f'{ref}{pos}{alt}'
    k = 0
    limit = min(len(ref), len(alt))
    while k < limit and ref[k] == alt[k]:
        k += 1
    start = pos + k
    dele = ref[k:]
    ins = alt[k:]
    if ins == '' and dele:
        if len(dele) == 1:
            return f'del{start}'
        return f'del{start}-{start + len(dele) - 1}'
    if dele == '' and ins:
        if len(ins) <= 6:
            return f'ins{start - 1}:{ins}'
        return f'ins{start - 1}:+{len(ins)}'
    return f'{ref}{pos}{alt}'


def mutation_label(row: dict[str, str]) -> str:
    """Return the first amino-acid change or a nucleotide label."""
    aa = row.get('aa_change', '')
    if aa:
        first = aa.split(';', 1)[0]
        if first:
            return first
    return nt_label(int(row['pos']), row['ref'], row['alt'])


def spread_labels(
    xs: list[float], lo: float, hi: float, gap: float
) -> list[float]:
    """Spread sorted label positions to enforce gap within [lo, hi]."""
    n = len(xs)
    if n == 0:
        return []
    if n > 1 and gap * (n - 1) > hi - lo:
        gap = (hi - lo) / (n - 1)
    blocks: list[list[float | int]] = []
    for i, x in enumerate(xs):
        blocks.append([x - i * gap, 1])
        while len(blocks) >= 2:
            prev_sum, prev_cnt = blocks[-2]
            curr_sum, curr_cnt = blocks[-1]
            if prev_sum * curr_cnt > curr_sum * prev_cnt:
                blocks[-2] = [prev_sum + curr_sum, prev_cnt + curr_cnt]
                blocks.pop()
            else:
                break
    upper = max(lo, hi - gap * (n - 1))
    result: list[float] = []
    i = 0
    for total, count in blocks:
        val = min(upper, max(lo, total / count))
        for _ in range(int(count)):
            result.append(val + i * gap)
            i += 1
    return result


def pack_rows(
    intervals: list[tuple[int, int]], max_rows: int = GENE_ROWS
) -> list[int]:
    """Assign intervals to rows to avoid overlaps, keeping input order."""
    if not intervals:
        return []
    n_rows = max(1, max_rows)
    order = sorted(
        range(len(intervals)),
        key=lambda i: (intervals[i][0], intervals[i][1], i),
    )
    row_ends = [float('-inf')] * n_rows
    assigned = [0] * len(intervals)
    for idx in order:
        start, end = intervals[idx]
        chosen = n_rows - 1
        for r in range(n_rows):
            if row_ends[r] < start:
                chosen = r
                break
        assigned[idx] = chosen
        if end > row_ends[chosen]:
            row_ends[chosen] = end
    return assigned


def read_gene_track(
    gff_path: Path, contigs: list[str]
) -> list[dict[str, str | int]]:
    """Read gene intervals from a GFF3 file, falling back to CDS."""
    if not contigs:
        return []
    contig_rank: dict[str, int] = {}
    for idx, contig in enumerate(contigs):
        contig_rank.setdefault(contig, idx)
    path = Path(gff_path)
    records = read_gff(path)
    labels = feature_labels(records)
    entries: set[tuple[str, int, int, str]] = set()
    for rec, label in zip(records, labels):
        if rec.kind != 'gene' or rec.seqid not in contig_rank:
            continue
        entries.add((rec.seqid, rec.start, rec.end, label))
    if not entries:
        for tr in read_transcripts(path):
            if tr.contig not in contig_rank or not tr.segments:
                continue
            start = min(s for s, _ in tr.segments)
            end = max(e for _, e in tr.segments)
            entries.add((tr.contig, start, end, tr.name))
    ordered = sorted(
        entries, key=lambda e: (contig_rank[e[0]], e[1], e[2], e[3])
    )
    return [
        {'contig': c, 'start': s, 'end': e, 'name': n}
        for c, s, e, n in ordered
    ]


def genome_offsets(
    contigs: list[str], lengths: dict[str, int]
) -> dict[str, int]:
    """Return cumulative start offsets for contigs in the given order."""
    offsets: dict[str, int] = {}
    total = 0
    for contig in contigs:
        offsets[contig] = total
        total += lengths[contig]
    return offsets


def _ordered_contigs(
    mutations: list[dict[str, str]],
    contig_lengths: dict[str, int] | None,
) -> list[str]:
    present: dict[str, None] = {}
    for m in mutations:
        present.setdefault(m['contig'], None)
    if not contig_lengths:
        return list(present)
    ordered = [c for c in contig_lengths if c in present]
    ordered.extend(c for c in present if c not in contig_lengths)
    return ordered


def _is_synonymous(label: str) -> bool:
    match = _SYNONYMOUS_RE.match(label)
    return match is not None and match.group(1) == match.group(2)


def _gene_has_mutation(
    pos_by_contig: dict[str, list[int]],
    contig: str,
    start: int,
    end: int,
) -> bool:
    positions = pos_by_contig.get(contig)
    if not positions:
        return False
    idx = bisect_left(positions, start)
    return idx < len(positions) and positions[idx] <= end


def lollipop(
    mutations: list[dict[str, str]],
    genes: list[dict[str, str | int]] | None,
    prefix: Path,
    contig_lengths: dict[str, int] | None = None,
) -> Figure:
    """Plot mutation positions, frequencies, labels, and optional genes."""
    prefix = Path(prefix)
    with matplotlib.rc_context(FIGURE_RC):
        plotted = list(mutations)
        plotted_contigs = _ordered_contigs(plotted, contig_lengths)
        max_pos: dict[str, int] = {}
        pos_by_contig: dict[str, list[int]] = {}
        for m in plotted:
            c = m['contig']
            p = int(m['pos'])
            pos_by_contig.setdefault(c, []).append(p)
            if c not in max_pos or p > max_pos[c]:
                max_pos[c] = p
        for positions in pos_by_contig.values():
            positions.sort()

        lengths = {
            c: (
                contig_lengths[c]
                if contig_lengths and c in contig_lengths
                else max_pos[c]
            )
            for c in plotted_contigs
        }
        offsets = genome_offsets(plotted_contigs, lengths)
        lo = 0
        hi = sum(lengths.values()) if plotted_contigs else 1

        events = sorted(
            [(offsets[m['contig']] + int(m['pos']), m) for m in plotted],
            key=lambda item: item[0],
        )

        kept_genes: list[tuple[dict[str, str | int], float, float]] = []
        if genes:
            contig_set = set(plotted_contigs)
            for g in genes:
                c = str(g['contig'])
                if c not in contig_set:
                    continue
                x0 = offsets[c] + int(g['start']) - 0.5
                x1 = offsets[c] + int(g['end']) + 0.5
                kept_genes.append((g, x0, x1))

        has_labels = 1 <= len(events) <= LABEL_LIMIT
        has_genes = bool(kept_genes)
        texts = [mutation_label(m) for _, m in events] if has_labels else []
        longest = max((len(t) for t in texts), default=0)
        band = min(2.6, max(1.0, 0.35 + 0.075 * longest))

        if has_genes:
            gene_rows = pack_rows([(x0, x1) for _, x0, x1 in kept_genes])
            n_gene_rows = max(gene_rows) + 1
        else:
            gene_rows = []
            n_gene_rows = 0

        heights: list[float] = []
        lab_row: int | None = None
        gene_row: int | None = None
        if has_labels:
            lab_row = len(heights)
            heights.append(band)
        mut_row = len(heights)
        heights.append(2.4)
        if has_genes:
            gene_row = len(heights)
            heights.append(0.32 * n_gene_rows + 0.1)

        fig = Figure(figsize=(10.0, sum(heights) + 0.9), layout='constrained')
        gs = fig.add_gridspec(len(heights), 1, height_ratios=heights)
        ax_mut = fig.add_subplot(gs[mut_row])
        ax_lab = (
            fig.add_subplot(gs[lab_row], sharex=ax_mut)
            if lab_row is not None
            else None
        )
        ax_gene = (
            fig.add_subplot(gs[gene_row], sharex=ax_mut)
            if gene_row is not None
            else None
        )

        if events:
            xs = [x for x, _ in events]
            pcts = [100.0 * float(m['fraction']) for _, m in events]
            ax_mut.vlines(xs, 0.0, pcts, colors='#B5B5B5', lw=1.0, zorder=2)

            present_types: list[str] = []
            seen_types: set[str] = set()
            for _, m in events:
                t = m['type']
                if t not in seen_types:
                    seen_types.add(t)
                    present_types.append(t)
            type_order = [t for t in _LOLLIPOP_TYPE_ORDER if t in seen_types]
            type_order.extend(
                t for t in present_types if t not in _LOLLIPOP_TYPE_ORDER
            )
            handles = []
            labels = []
            for mut_type in type_order:
                pts = [
                    (x, 100.0 * float(m['fraction']))
                    for x, m in events
                    if m['type'] == mut_type
                ]
                handle = ax_mut.scatter(
                    [p[0] for p in pts],
                    [p[1] for p in pts],
                    s=36,
                    color=_type_colour(mut_type),
                    edgecolors='white',
                    linewidths=0.8,
                    zorder=3,
                    label=mut_type,
                )
                handles.append(handle)
                labels.append(mut_type)
            fig.legend(
                handles,
                labels,
                loc='outside upper right',
                ncols=len(handles),
            )

        ax_mut.set_ylim(0, 108)
        ax_mut.set_yticks([0, 25, 50, 75, 100])
        ax_mut.grid(axis='y')
        ax_mut.set_ylabel('Samples carrying (%)')

        if len(plotted_contigs) > 1:
            boundaries = [offsets[c] for c in plotted_contigs[1:]]
            for b in boundaries:
                ax_mut.axvline(
                    b, linestyle='--', color=NEUTRAL, linewidth=0.6, zorder=1
                )
                if ax_gene is not None:
                    ax_gene.axvline(
                        b,
                        linestyle='--',
                        color=NEUTRAL,
                        linewidth=0.6,
                        zorder=1,
                    )
            if len(plotted_contigs) <= 12:
                dx = 0.005 * (hi - lo)
                for c in plotted_contigs:
                    ax_mut.text(
                        offsets[c] + dx,
                        104,
                        c,
                        fontsize=7,
                        color=NEUTRAL,
                        ha='left',
                        va='top',
                    )

        if ax_lab is not None:
            xs = [float(x) for x, _ in events]
            spread = spread_labels(xs, lo, hi, gap=(hi - lo) / 62)
            ax_lab.set_ylim(0, band)
            ax_lab.set_xlim(lo, hi)
            ax_lab.axis('off')
            for i, (x, vx, text) in enumerate(zip(xs, spread, texts)):
                ax_lab.add_line(
                    Line2D(
                        [x, x, vx, vx],
                        [0, 0.12, 0.42, 0.5],
                        color='#B5B5B5',
                        linewidth=0.7,
                        gid=f'connector:{i}',
                    )
                )
                ax_lab.text(
                    vx,
                    0.55,
                    text,
                    rotation=90,
                    rotation_mode='anchor',
                    ha='left',
                    va='center',
                    fontsize=7.5,
                    color=NEUTRAL if _is_synonymous(text) else INK,
                    gid=f'label:{i}',
                    clip_on=False,
                )

        gene_has_mut: list[bool] = []
        if ax_gene is not None:
            for i, ((g, x0, x1), row) in enumerate(zip(kept_genes, gene_rows)):
                name = str(g['name'])
                has_mut = _gene_has_mutation(
                    pos_by_contig,
                    str(g['contig']),
                    int(g['start']),
                    int(g['end']),
                )
                gene_has_mut.append(has_mut)
                facecolor = '#CFE3F1' if has_mut else TRACK_BG
                edgecolor = '#4A90C2' if has_mut else '#BDBDBD'
                rect = Rectangle(
                    (x0, -row - 0.35),
                    x1 - x0,
                    0.7,
                    facecolor=facecolor,
                    edgecolor=edgecolor,
                    linewidth=0.6,
                    gid=f'gene:{name}:{i}',
                )
                ax_gene.add_patch(rect)
                est_width = len(name) * 7 * 0.6 / 72 * (hi - lo) / 9.0
                if name and est_width <= 0.95 * (x1 - x0):
                    ax_gene.text(
                        (x0 + x1) / 2,
                        -row,
                        name,
                        ha='center',
                        va='center',
                        fontsize=7,
                        color=INK,
                        clip_on=True,
                    )
            ax_gene.set_ylim(-n_gene_rows + 0.5, 0.5)
            ax_gene.set_xlim(lo, hi)
            ax_gene.set_yticks([])
            ax_gene.spines['left'].set_visible(False)
            ax_gene.set_ylabel(
                'Genes (GFF3)',
                fontsize=8,
                rotation=0,
                ha='right',
                va='center',
            )

        ax_mut.set_xlim(lo, hi)
        bottom_ax = ax_gene if ax_gene is not None else ax_mut
        x_label = (
            'Position along concatenated contigs (bp)'
            if len(plotted_contigs) > 1
            else 'Position (bp)'
        )
        bottom_ax.set_xlabel(x_label)
        _bp_axis(bottom_ax.xaxis)
        if ax_gene is not None:
            ax_mut.tick_params(axis='x', labelbottom=False)

        top_ax = ax_lab if ax_lab is not None else ax_mut
        top_ax.set_title('Mutations along the reference')

        header = [
            'contig',
            'pos',
            'ref',
            'alt',
            'type',
            'n_samples',
            'n_total',
            'fraction',
            'label',
            'aa_change',
            'gene',
            'product',
        ]
        rows = [
            [
                m.get('contig', ''),
                int(m['pos']),
                m.get('ref', ''),
                m.get('alt', ''),
                m.get('type', ''),
                m.get('n_samples', ''),
                m.get('n_total', ''),
                float(m['fraction']),
                mutation_label(m),
                m.get('aa_change', ''),
                m.get('gene', ''),
                m.get('product', ''),
            ]
            for m in plotted
        ]
        _save(fig, prefix, header, rows)
        if genes is not None:
            genes_tsv = prefix.parent / f'{prefix.name}_genes.tsv'
            gene_header = [
                'contig',
                'start',
                'end',
                'name',
                'row',
                'has_mutation',
            ]
            gene_tsv_rows = [
                [
                    str(g['contig']),
                    int(g['start']),
                    int(g['end']),
                    str(g['name']),
                    row,
                    1 if has_mut else 0,
                ]
                for (g, _, _), row, has_mut in zip(
                    kept_genes, gene_rows, gene_has_mut
                )
            ]
            with genes_tsv.open('w', encoding='utf-8', newline='') as f:
                writer = csv.writer(f, delimiter='\t', lineterminator='\n')
                writer.writerow(gene_header)
                writer.writerows(gene_tsv_rows)
        return fig


def density_map(
    density: list[dict[str, str]],
    hotspots: list[dict[str, str]],
    contig_lengths: dict[str, int],
    prefix: Path,
) -> Figure:
    """Plot mutation density along contigs with hotspot brackets."""
    with matplotlib.rc_context(FIGURE_RC):
        contigs = list(contig_lengths.items())
        height = min(8.0, 1.4 + 0.45 * max(1, len(contigs)))
        fig, ax = _new_figure(9.0, height)
        contig_index = {name: idx for idx, (name, _) in enumerate(contigs)}

        for idx, (name, length) in enumerate(contigs):
            bg = Rectangle(
                (0, idx - 0.25),
                length,
                0.5,
                facecolor=TRACK_BG,
                edgecolor='none',
                gid=f'contig:{name}',
                zorder=1,
            )
            ax.add_patch(bg)

        patches: list[Rectangle] = []
        values: list[float] = []
        tsv_rows: list[list] = []
        for row in density:
            contig = row['contig']
            start0 = int(row['start0'])
            end0 = int(row['end0'])
            val = float(row['density_per_kb'])
            tsv_rows.append([contig, start0, end0, val])
            if contig in contig_index and val > 0.0:
                idx = contig_index[contig]
                patches.append(
                    Rectangle((start0, idx - 0.25), end0 - start0, 0.5)
                )
                values.append(val)

        max_val = max(values) if values and max(values) > 0.0 else 1.0
        coll = PatchCollection(
            patches,
            cmap=SEQUENTIAL_CMAP,
            norm=Normalize(vmin=0.0, vmax=max_val),
            edgecolors='none',
            zorder=2,
        )
        coll.set_array(np.array(values, dtype=float))
        ax.add_collection(coll)

        has_high = False
        has_possible = False
        for i, hs in enumerate(hotspots):
            contig = hs['contig']
            if contig not in contig_index:
                continue
            y = contig_index[contig] + 0.38
            conf = hs['confidence']
            if conf == 'high_confidence':
                lw = HIGH_WIDTH
                has_high = True
            else:
                lw = POSSIBLE_WIDTH
                has_possible = True
            line = Line2D(
                [int(hs['start0']), int(hs['end0'])],
                [y, y],
                color=INK,
                linewidth=lw,
                gid=f'hotspot:{conf}:{i}',
                zorder=4,
            )
            ax.add_line(line)

        handles: list[Line2D] = []
        if has_high:
            handles.append(
                Line2D(
                    [],
                    [],
                    color=INK,
                    linewidth=HIGH_WIDTH,
                    label='High-confidence hotspot',
                )
            )
        if has_possible:
            handles.append(
                Line2D(
                    [],
                    [],
                    color=INK,
                    linewidth=POSSIBLE_WIDTH,
                    label='Possible hotspot',
                )
            )
        if handles:
            ax.legend(handles=handles, loc='lower right')

        max_len = max(contig_lengths.values(), default=1)
        ax.set_xlim(0, max(1, max_len))
        ax.set_ylim(-0.6, max(1, len(contigs)) - 0.4)
        if contigs:
            ax.set_yticks(range(len(contigs)))
            ax.set_yticklabels([name for name, _ in contigs])

        _bp_axis(ax.xaxis)
        ax.spines['left'].set_visible(False)
        ax.tick_params(axis='y', length=0)

        cbar = fig.colorbar(coll, ax=ax, fraction=0.03, pad=0.02)
        cbar.set_label('Density (sites per kb)')
        cbar.outline.set_visible(False)
        ax.set_xlabel('Position (bp)')
        ax.set_ylabel('Contig (name)')
        ax.set_title('Mutation density and hotspots')

        header = ['contig', 'start0', 'end0', 'density_per_kb']
        _save(fig, prefix, header, tsv_rows)
        return fig


def rainfall(mutations: list[dict[str, str]], prefix: Path) -> Figure:
    """Plot inter-mutation distances along each contig on a log scale."""
    with matplotlib.rc_context(FIGURE_RC):
        fig, ax = _new_figure(9.0, 3.6)
        contig_order: dict[str, int] = {}
        for m in mutations:
            contig_order.setdefault(m['contig'], len(contig_order))

        ordered = sorted(
            mutations, key=lambda m: (contig_order[m['contig']], int(m['pos']))
        )

        prev_pos: dict[str, int] = {}
        points: list[tuple[str, int, str, int]] = []
        for m in ordered:
            contig = m['contig']
            pos = int(m['pos'])
            if contig in prev_pos:
                dist = pos - prev_pos[contig]
                points.append((contig, pos, m['type'], dist))
            prev_pos[contig] = pos

        if points:
            by_type: dict[str, list[tuple[int, int]]] = {}
            for _, pos, mut_type, dist in points:
                by_type.setdefault(mut_type, []).append((pos, max(1, dist)))
            for mut_type, pts in by_type.items():
                ax.scatter(
                    [p[0] for p in pts],
                    [p[1] for p in pts],
                    color=_type_colour(mut_type),
                    s=16,
                    edgecolors='white',
                    linewidths=0.4,
                    label=mut_type,
                    zorder=3,
                )
            ax.legend(title=None, loc='upper left', ncols=3)
        else:
            ax.set_ylim(1, 10)

        ax.set_yscale('log')
        ax.grid(axis='y', which='major')
        _bp_axis(ax.xaxis)
        ax.set_xlabel('Position (bp)')
        ax.set_ylabel('Distance to previous mutation (bp)')
        ax.set_title('Distance between consecutive mutations')

        header = ['contig', 'pos', 'type', 'distance']
        rows = [[c, p, t, d] for c, p, t, d in points]
        _save(fig, prefix, header, rows)
        return fig


def threshold_plot(curve: list[dict[str, str]], prefix: Path) -> Figure:
    """Plot cumulative entropy vs k-mer sample count and selected threshold."""
    with matplotlib.rc_context(FIGURE_RC):
        fig, ax = _new_figure(7.0, 3.6)
        xs: list[int] = []
        ys: list[float] = []
        selected_x: int | None = None
        rows: list[list] = []

        for row in curve:
            cnt = int(row['count_value'])
            ent = float(row['entropy_sum'])
            sel = int(row['selected'])
            xs.append(cnt)
            ys.append(ent)
            rows.append([cnt, ent, sel])
            if sel == 1:
                selected_x = cnt

        if xs:
            if len(xs) <= 60:
                ax.plot(
                    xs,
                    ys,
                    marker='o',
                    markersize=3.5,
                    color=OKABE_ITO[4],
                    linewidth=1.6,
                )
            else:
                ax.plot(xs, ys, color=OKABE_ITO[4], linewidth=1.6)
        if selected_x is not None:
            ax.axvline(
                selected_x,
                linestyle='--',
                color=INK,
                linewidth=1.0,
                gid='threshold',
            )
            ax.axvspan(
                selected_x,
                max(xs),
                color=OKABE_ITO[4],
                alpha=0.08,
                linewidth=0,
            )
            x_min, x_max = min(xs), max(xs)
            if x_max > x_min and selected_x >= x_min + 0.75 * (x_max - x_min):
                xytext, ha = (-4, -4), 'right'
            else:
                xytext, ha = (4, -4), 'left'
            ax.annotate(
                f'threshold = {selected_x}',
                xy=(selected_x, 1.0),
                xycoords=('data', 'axes fraction'),
                xytext=xytext,
                textcoords='offset points',
                ha=ha,
                va='top',
                fontsize=8,
                color=INK,
            )

        ax.grid(axis='y')
        ax.set_xlabel('Samples containing the k-mer (count)')
        ax.set_ylabel('Cumulative entropy (bits)')
        ax.set_title('Entropy threshold selection')

        header = ['count_value', 'entropy_sum', 'selected']
        _save(fig, prefix, header, rows)
        return fig


def sample_heatmap(
    per_sample: Iterable[dict[str, str]], window: int, prefix: Path
) -> Figure:
    """Plot per-sample mutation counts binned into genome windows.

    `per_sample` is iterated up to three times.
    """
    with matplotlib.rc_context(FIGURE_RC):
        has_rows = any(r.get('support') != 'none' for r in per_sample)
        if not has_rows:
            samples: list[str] = []
            n_samples = 1
            n_windows = 1
            n_contigs = 1
            matrix = np.zeros((1, 1), dtype=int)
            rows: Iterable[list] = []
        else:
            names: set[str] = set()
            contig_max: dict[str, int] = {}
            for r in per_sample:
                if r.get('support') == 'none':
                    continue
                names.add(r['sample'])
                contig = r['contig']
                pos = int(r['pos'])
                if contig not in contig_max or pos > contig_max[contig]:
                    contig_max[contig] = pos
            samples = sorted(names)
            n_samples = len(samples)
            n_contigs = len(contig_max)
            sample_idx = {s: i for i, s in enumerate(samples)}

            offsets: dict[str, int] = {}
            total_len = 0
            for contig, max_pos in contig_max.items():
                offsets[contig] = total_len
                total_len += max_pos

            n_windows = max(1, (max(1, total_len) - 1) // window + 1)
            matrix = np.zeros((n_samples, n_windows), dtype=int)
            for r in per_sample:
                if r.get('support') == 'none':
                    continue
                s_i = sample_idx[r['sample']]
                g_pos = offsets[r['contig']] + max(0, int(r['pos']) - 1)
                w_i = g_pos // window
                matrix[s_i, w_i] += 1

            rows = (
                [samples[s_i], int(w_i), int(matrix[s_i, w_i])]
                for s_i, w_i in zip(*np.nonzero(matrix))
            )

        height = min(7.0, 1.6 + 0.12 * n_samples)
        fig, ax = _new_figure(9.0, height)
        masked = np.ma.masked_equal(matrix, 0)
        cmap = SEQUENTIAL_CMAP.with_extremes(bad=TRACK_BG)
        im = ax.imshow(
            masked,
            aspect='auto',
            cmap=cmap,
            interpolation='nearest',
            extent=(0, n_windows * window, n_samples - 0.5, -0.5),
        )
        cbar = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
        cbar.set_label('Mutations (count)')
        cbar.locator = MaxNLocator(integer=True)
        cbar.update_ticks()
        cbar.outline.set_visible(False)

        _bp_axis(ax.xaxis)
        if n_contigs > 1:
            ax.set_xlabel('Position along concatenated contigs (bp)')
        else:
            ax.set_xlabel('Position (bp)')
        if samples and n_samples <= 40:
            ax.set_yticks(range(n_samples))
            ax.set_yticklabels(samples, fontsize=6.5)
            ax.set_ylabel('Sample (name)')
        else:
            ax.set_ylabel('Sample (index)')
        ax.set_title('Mutations per sample and window')

        header = ['sample', 'window', 'count']
        _save(fig, prefix, header, rows)
        return fig


def stability_plot(rows: list[dict[str, str]], prefix: Path) -> Figure:
    """Plot subsample Jaccard similarity to the full sample set."""
    with matplotlib.rc_context(FIGURE_RC):
        fig, ax = _new_figure(7.0, 3.6)
        groups: dict[int, list[float]] = {}
        for row in rows:
            n = int(row['n_samples'])
            j = float(row['jaccard_to_full'])
            groups.setdefault(n, []).append(j)

        tsv_rows: list[list] = []
        if groups:
            xs_rep: list[int] = []
            ys_rep: list[float] = []
            xs_mean: list[int] = []
            ys_mean: list[float] = []
            for n in sorted(groups):
                vals = groups[n]
                mean_val = sum(vals) / len(vals)
                xs_mean.append(n)
                ys_mean.append(mean_val)
                for v in vals:
                    xs_rep.append(n)
                    ys_rep.append(v)
                tsv_rows.append(
                    [
                        n,
                        round(mean_val, 6),
                        round(min(vals), 6),
                        round(max(vals), 6),
                    ]
                )

            ax.scatter(
                xs_rep,
                ys_rep,
                color=NEUTRAL,
                s=10,
                alpha=0.5,
                linewidths=0,
                zorder=2,
                label='Replicate',
            )
            ax.plot(
                xs_mean,
                ys_mean,
                color=OKABE_ITO[4],
                linewidth=1.6,
                marker='o',
                markersize=4,
                zorder=3,
                label='Mean',
            )
            ax.legend(loc='lower right')

        ax.set_ylim(0.0, 1.02)
        ax.grid(axis='y')
        ax.set_xlabel('Samples in subsample (count)')
        ax.set_ylabel('Jaccard to full sample set (ratio)')
        ax.set_title('Sample sufficiency')

        header = ['n_samples', 'mean_jaccard', 'min_jaccard', 'max_jaccard']
        _save(fig, prefix, header, tsv_rows)
        return fig


def _read_tsv(
    path: Path, fieldnames: tuple[str, ...] | None = None
) -> list[dict[str, str]]:
    """Read a tab-delimited table into a list of row dicts."""
    with path.open('r', encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f, fieldnames=fieldnames, delimiter='\t'))


class _TsvRows:
    """Rows of a tab-delimited table, read from disk on every iteration."""

    def __init__(self, path: Path) -> None:
        self.path = Path(path)

    def __iter__(self) -> Iterator[dict[str, str]]:
        with self.path.open('r', encoding='utf-8', newline='') as f:
            yield from csv.DictReader(f, delimiter='\t')

    def __bool__(self) -> bool:
        return next(iter(self), None) is not None


def _read_contig_lengths(vcf_path: Path) -> dict[str, int]:
    """Parse contig names and lengths from VCF header lines in order."""
    lengths: dict[str, int] = {}
    with vcf_path.open('r', encoding='utf-8') as f:
        for line in f:
            if not line.startswith('#'):
                break
            match = _CONTIG_RE.match(line)
            if match:
                lengths[match.group(1)] = int(match.group(2))
    return lengths


def _read_density_window(run_json_path: Path) -> int:
    """Read the density window size from run.json."""
    data = json.loads(run_json_path.read_text(encoding='utf-8'))
    return int(data['density']['window'])


def plot_class(
    class_dir: Path, annotation_path: str | Path | None = None
) -> list[Path]:
    """Generate static SVG and TSV plots for a called mutation class."""
    class_dir = Path(class_dir)
    plots_dir = class_dir / 'plots'
    mutations = _read_tsv(class_dir / 'mutations.tsv')
    per_sample = _TsvRows(class_dir / 'per_sample.tsv')
    curve = _read_tsv(class_dir / 'threshold.tsv')
    hotspots = _read_tsv(class_dir / 'hotspots.tsv')
    density = _read_tsv(class_dir / 'density.bedGraph', _DENSITY_FIELDS)
    contig_lengths = _read_contig_lengths(class_dir / 'mutations.vcf')
    window = _read_density_window(class_dir / 'run.json')

    svgs: list[Path] = []
    if len(mutations) <= LOLLIPOP_LIMIT:
        genes: list[dict[str, str | int]] | None = None
        if annotation_path is not None:
            ann_path = Path(annotation_path)
            if ann_path.is_file():
                contigs = _ordered_contigs(mutations, contig_lengths)
                genes = read_gene_track(ann_path, contigs)
        prefix = plots_dir / 'lollipop'
        lollipop(mutations, genes, prefix, contig_lengths=contig_lengths)
        svgs.append(prefix.with_suffix('.svg'))

    specs = (
        ('density', density_map, (density, hotspots, contig_lengths)),
        ('rainfall', rainfall, (mutations,)),
        ('threshold', threshold_plot, (curve,)),
        ('samples', sample_heatmap, (per_sample, window)),
    )
    for name, fn, args in specs:
        prefix = plots_dir / name
        fn(*args, prefix)
        svgs.append(prefix.with_suffix('.svg'))

    stability_path = class_dir / 'stability.tsv'
    if stability_path.exists():
        prefix = plots_dir / 'stability'
        stability_plot(_read_tsv(stability_path), prefix)
        svgs.append(prefix.with_suffix('.svg'))

    return sorted(svgs)
