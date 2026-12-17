"""Static SVG and TSV figure generators for get-mutations outputs."""

import csv
import json
import re
from collections.abc import Iterable, Iterator
from pathlib import Path

import matplotlib
import numpy as np
from matplotlib.collections import PatchCollection
from matplotlib.colors import Normalize
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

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
DENSITY_CMAP = 'viridis'
HIGH_WIDTH = 2.5
POSSIBLE_WIDTH = 1.0
LOLLIPOP_LIMIT = 300
_CONTIG_RE = re.compile(r'^##contig=<ID=([^,>]+),length=(\d+)>')
_DENSITY_FIELDS = ('contig', 'start0', 'end0', 'density_per_kb')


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


def _new_figure() -> tuple[Figure, matplotlib.axes.Axes]:
    """Create a standalone Figure and single Axes without pyplot."""
    fig = Figure(figsize=(8, 4.5), layout='constrained')
    ax = fig.add_subplot(1, 1, 1)
    return fig, ax


def _type_colour(mut_type: str) -> str:
    """Return the Okabe-Ito colour for a mutation type."""
    return TYPE_COLOURS.get(mut_type, OKABE_ITO[0])


def lollipop(
    mutations: list[dict[str, str]],
    annotation: list[tuple[str, int, int]] | None,
    prefix: Path,
) -> Figure:
    """Plot mutation positions and sample fractions as a lollipop chart."""
    fig, ax = _new_figure()
    plotted = list(mutations)

    if plotted:
        xs_all = [int(m['pos']) for m in plotted]
        ys_all = [float(m['fraction']) for m in plotted]
        ax.vlines(xs_all, 0.0, ys_all, colors='#888888', linewidth=1.0)
        by_type: dict[str, list[tuple[int, float]]] = {}
        for m in plotted:
            by_type.setdefault(m['type'], []).append(
                (int(m['pos']), float(m['fraction']))
            )
        for mut_type, pts in by_type.items():
            ax.scatter(
                [p[0] for p in pts],
                [p[1] for p in pts],
                color=_type_colour(mut_type),
                label=mut_type,
                zorder=3,
            )
        ax.legend()

    if annotation:
        x_trans = ax.get_xaxis_transform()
        for i, (name, start, end) in enumerate(annotation):
            x0 = min(int(start), int(end))
            width = max(1, abs(int(end) - int(start)))
            rect = Rectangle(
                (x0, -0.06),
                width,
                0.04,
                facecolor='#CCCCCC',
                edgecolor='#666666',
                transform=x_trans,
                clip_on=False,
                gid=f'gene:{name}:{i}',
            )
            ax.add_patch(rect)

    ax.set_ylim(0.0, 1.05)
    ax.set_xlabel('Position (bp)')
    ax.set_ylabel('Samples carrying (fraction)')
    ax.set_title('Mutations along the reference')

    header = ['contig', 'pos', 'ref', 'alt', 'type', 'fraction']
    rows = [
        [
            m['contig'],
            int(m['pos']),
            m['ref'],
            m['alt'],
            m['type'],
            float(m['fraction']),
        ]
        for m in plotted
    ]
    _save(fig, prefix, header, rows)
    return fig


def density_map(
    density: list[dict[str, str]],
    hotspots: list[dict[str, str]],
    contig_lengths: dict[str, int],
    prefix: Path,
) -> Figure:
    """Plot mutation density along contigs with hotspot brackets."""
    fig, ax = _new_figure()
    contigs = list(contig_lengths.items())
    contig_index = {name: idx for idx, (name, _) in enumerate(contigs)}

    for idx, (name, length) in enumerate(contigs):
        bg = Rectangle(
            (0, idx - 0.3),
            length,
            0.6,
            facecolor='#E0E0E0',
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
        if contig in contig_index:
            idx = contig_index[contig]
            patches.append(Rectangle((start0, idx - 0.3), end0 - start0, 0.6))
            values.append(val)

    max_val = max(values) if values and max(values) > 0.0 else 1.0
    coll = PatchCollection(
        patches,
        cmap=DENSITY_CMAP,
        norm=Normalize(vmin=0.0, vmax=max_val),
        edgecolors='none',
        zorder=2,
    )
    coll.set_array(np.array(values, dtype=float))
    ax.add_collection(coll)

    for i, hs in enumerate(hotspots):
        contig = hs['contig']
        if contig not in contig_index:
            continue
        y = contig_index[contig] + 0.4
        conf = hs['confidence']
        lw = HIGH_WIDTH if conf == 'high_confidence' else POSSIBLE_WIDTH
        line = Line2D(
            [int(hs['start0']), int(hs['end0'])],
            [y, y],
            color='#000000',
            linewidth=lw,
            gid=f'hotspot:{conf}:{i}',
            zorder=4,
        )
        ax.add_line(line)

    max_len = max(contig_lengths.values(), default=1)
    ax.set_xlim(0, max(1, max_len))
    ax.set_ylim(-0.6, max(1, len(contigs)) - 0.4)
    if contigs:
        ax.set_yticks(range(len(contigs)))
        ax.set_yticklabels([name for name, _ in contigs])

    cbar = fig.colorbar(coll, ax=ax)
    cbar.set_label('Density (sites per kb)')
    ax.set_xlabel('Position (bp)')
    ax.set_ylabel('Contig (name)')
    ax.set_title('Mutation density and hotspots')

    header = ['contig', 'start0', 'end0', 'density_per_kb']
    _save(fig, prefix, header, tsv_rows)
    return fig


def rainfall(mutations: list[dict[str, str]], prefix: Path) -> Figure:
    """Plot inter-mutation distances along each contig on a log scale."""
    fig, ax = _new_figure()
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
                label=mut_type,
            )
        ax.legend()
    else:
        ax.set_ylim(1, 10)

    ax.set_yscale('log')
    ax.set_xlabel('Position (bp)')
    ax.set_ylabel('Distance to previous mutation (bp)')
    ax.set_title('Distance between consecutive mutations')

    header = ['contig', 'pos', 'type', 'distance']
    rows = [[c, p, t, d] for c, p, t, d in points]
    _save(fig, prefix, header, rows)
    return fig


def threshold_plot(curve: list[dict[str, str]], prefix: Path) -> Figure:
    """Plot cumulative entropy vs k-mer sample count and selected threshold."""
    fig, ax = _new_figure()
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
        ax.plot(xs, ys, marker='o', color=OKABE_ITO[4])
    if selected_x is not None:
        ax.axvline(
            selected_x, linestyle='--', color='#000000', gid='threshold'
        )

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

    `per_sample` is iterated twice.
    """
    fig, ax = _new_figure()
    if not per_sample:
        matrix = np.zeros((1, 1), dtype=int)
        rows: Iterable[list] = []
    else:
        names: set[str] = set()
        contig_max: dict[str, int] = {}
        for r in per_sample:
            names.add(r['sample'])
            contig = r['contig']
            pos = int(r['pos'])
            if contig not in contig_max or pos > contig_max[contig]:
                contig_max[contig] = pos
        samples = sorted(names)
        sample_idx = {s: i for i, s in enumerate(samples)}

        offsets: dict[str, int] = {}
        total_len = 0
        for contig, max_pos in contig_max.items():
            offsets[contig] = total_len
            total_len += max_pos

        n_windows = max(1, (max(1, total_len) - 1) // window + 1)
        matrix = np.zeros((len(samples), n_windows), dtype=int)
        for r in per_sample:
            s_i = sample_idx[r['sample']]
            g_pos = offsets[r['contig']] + max(0, int(r['pos']) - 1)
            w_i = g_pos // window
            matrix[s_i, w_i] += 1

        rows = (
            [samples[s_i], int(w_i), int(matrix[s_i, w_i])]
            for s_i, w_i in zip(*np.nonzero(matrix))
        )

    im = ax.imshow(
        matrix, aspect='auto', cmap=DENSITY_CMAP, interpolation='nearest'
    )
    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label('Mutations (count)')
    ax.set_xlabel('Genome window (index)')
    ax.set_ylabel('Sample (index)')
    ax.set_title('Mutations per sample and window')

    header = ['sample', 'window', 'count']
    _save(fig, prefix, header, rows)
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


def plot_class(class_dir: Path) -> list[Path]:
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
        prefix = plots_dir / 'lollipop'
        lollipop(mutations, None, prefix)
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

    return sorted(svgs)
