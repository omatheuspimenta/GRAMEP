"""Build HTML report for one class."""

import base64
import csv
import importlib.util
import json
import re
import tomllib
from collections import defaultdict
from datetime import datetime
from pathlib import Path

from jinja2 import Environment, FileSystemLoader

from gramep.plots import (
    HIGH_WIDTH,
    INK,
    LABEL_LIMIT,
    NEUTRAL,
    OKABE_ITO,
    POSSIBLE_WIDTH,
    TRACK_BG,
    TYPE_COLOURS,
    _read_contig_lengths,
    genome_offsets,
    nt_label,
    spread_labels,
)

_HERE = Path(__file__).resolve().parent
_TEMPLATES = _HERE / 'templates'
_STATIC = _HERE / 'static'
_XML_RE = re.compile(r'^\s*<\?xml[^?]*\?>\s*', re.IGNORECASE)
_DOCTYPE_RE = re.compile(r'^\s*<!DOCTYPE[^>]*>\s*', re.IGNORECASE)
_SVG_ID_RE = re.compile(r'\bid="([^"]+)"')
_SVG_HREF_RE = re.compile(r'((?:xlink:)?href)="#([^"]+)"')
_SVG_URL_RE = re.compile(r'url\(#([^)]+)\)')
_SYNONYMOUS_RE = re.compile(r'^[^:]+:([A-Z*])\d+([A-Z*])$')
_LOLLIPOP_TYPE_ORDER = ('SNP', 'INS', 'DEL')
_SEQ_COLORSCALE = [[0, '#9ECAE1'], [0.5, '#3A7DB8'], [1, '#08306B']]
_FONT_FAMILY = ', '.join(
    ('system-ui', '-apple-system', 'Segoe UI', 'Roboto', 'sans-serif')
)
_PLOT_CONFIG = {
    'displaylogo': False,
    'modeBarButtonsToRemove': ['select2d', 'lasso2d', 'autoScale2d'],
}
_MUTATION_LIMIT = 100
_SUMMARY_FIELDS = (
    'counts.n_samples',
    'k_selection.value',
    'counts.threshold',
    'counts.n_informative',
    'counts.n_exclusive',
    'counts.n_rescued',
    'counts.n_events',
    'counts.n_signals',
    'counts.n_unplaced',
    'density.n_islands',
)
_SECTION_IDS = (
    'summary',
    'kmers',
    'mutations',
    'distribution',
    'hotspots',
    'sufficiency',
    'classification',
    'methods',
    'parameters',
)


def plotly_available() -> bool:
    """Return True if the optional plotly package is importable."""
    return importlib.util.find_spec('plotly') is not None


def _axis_ref(prefix: str, row: int) -> str:
    return prefix if row == 1 else f'{prefix}{row}'


def _is_synonymous(label: str) -> bool:
    match = _SYNONYMOUS_RE.match(label)
    return match is not None and match.group(1) == match.group(2)


def _gene_text(row: dict[str, str]) -> str:
    gene = row.get('gene', '')
    product = row.get('product', '')
    if gene and product:
        return f'{gene}: {product}'
    if gene or product:
        return gene or product
    return '-'


def _plotly_config(filename: str) -> dict:
    return {
        **_PLOT_CONFIG,
        'toImageButtonOptions': {'format': 'svg', 'filename': filename},
    }


def _interactive_lollipop(
    class_dir: Path, text: dict, include_plotlyjs: bool
) -> str | None:
    rows = _read_tsv(class_dir / 'plots' / 'lollipop.tsv')
    if rows is None:
        return None
    import plotly.graph_objects as go
    import plotly.io as pio
    from plotly.subplots import make_subplots

    vcf_path = class_dir / 'mutations.vcf'
    contig_lengths = (
        _read_contig_lengths(vcf_path) if vcf_path.is_file() else {}
    )
    max_pos: dict[str, int] = {}
    for row in rows:
        contig = row['contig']
        pos = int(row['pos'])
        if contig not in max_pos or pos > max_pos[contig]:
            max_pos[contig] = pos
    plotted_contigs = [c for c in contig_lengths if c in max_pos]
    plotted_contigs.extend(c for c in max_pos if c not in contig_lengths)
    lengths = {
        c: contig_lengths[c] if c in contig_lengths else max_pos[c]
        for c in plotted_contigs
    }
    offsets = genome_offsets(plotted_contigs, lengths)
    lo = 0
    hi = sum(lengths.values()) if plotted_contigs else 1

    events = sorted(
        [(offsets[r['contig']] + int(r['pos']), r) for r in rows],
        key=lambda item: item[0],
    )
    contig_set = set(plotted_contigs)
    raw_genes = _read_tsv(class_dir / 'plots' / 'lollipop_genes.tsv') or []
    genes = [
        (
            g,
            offsets[g['contig']] + int(g['start']) - 0.5,
            offsets[g['contig']] + int(g['end']) + 0.5,
        )
        for g in raw_genes
        if g['contig'] in contig_set
    ]

    has_labels = 1 <= len(events) <= LABEL_LIMIT
    has_genes = bool(genes)
    n_gene_rows = max((int(g['row']) for g, _, _ in genes), default=-1) + 1

    row_px: list[int] = []
    lab_row: int | None = None
    gene_row: int | None = None
    if has_labels:
        max_label_len = max(len(r['label']) for _, r in events)
        row_px.append(max(120, 45 + 7 * max_label_len))
        lab_row = len(row_px)
    row_px.append(300)
    mut_row = len(row_px)
    if has_genes:
        row_px.append(28 * n_gene_rows + 10)
        gene_row = len(row_px)

    total_px = sum(row_px)
    fig = make_subplots(
        rows=len(row_px),
        cols=1,
        shared_xaxes=True,
        vertical_spacing=0.02,
        row_heights=[h / total_px for h in row_px],
    )
    annotations: list[dict] = []
    shapes: list[dict] = []
    hover = text['interactive']

    if lab_row is not None:
        xs = [float(x) for x, _ in events]
        spread = spread_labels(xs, lo, hi, (hi - lo) / 62)
        conn_x: list[float | None] = []
        conn_y: list[float | None] = []
        lab_xref = _axis_ref('x', lab_row)
        lab_yref = _axis_ref('y', lab_row)
        for x, v, (_, r) in zip(xs, spread, events):
            conn_x.extend([x, x, v, v, None])
            conn_y.extend([0, 0.2, 0.45, 0.5, None])
            label = r['label']
            annotations.append(
                {
                    'x': v,
                    'y': 0.53,
                    'xref': lab_xref,
                    'yref': lab_yref,
                    'text': label,
                    'textangle': -90,
                    'xanchor': 'center',
                    'yanchor': 'bottom',
                    'showarrow': False,
                    'font': {
                        'size': 11,
                        'color': NEUTRAL if _is_synonymous(label) else INK,
                    },
                }
            )
        fig.add_trace(
            go.Scatter(
                x=conn_x,
                y=conn_y,
                mode='lines',
                line={'color': '#B5B5B5', 'width': 1},
                hoverinfo='skip',
                showlegend=False,
            ),
            row=lab_row,
            col=1,
        )
        fig.update_yaxes(
            range=[0, 1],
            visible=False,
            fixedrange=True,
            row=lab_row,
            col=1,
        )

    if events:
        stem_x: list[int | None] = []
        stem_y: list[float | None] = []
        present_types: list[str] = []
        seen_types: set[str] = set()
        for x, r in events:
            stem_x.extend([x, x, None])
            stem_y.extend([0.0, 100.0 * float(r['fraction']), None])
            t = r['type']
            if t not in seen_types:
                seen_types.add(t)
                present_types.append(t)
        fig.add_trace(
            go.Scatter(
                x=stem_x,
                y=stem_y,
                mode='lines',
                line={'color': '#B5B5B5', 'width': 1.2},
                hoverinfo='skip',
                showlegend=False,
            ),
            row=mut_row,
            col=1,
        )
        type_order = [t for t in _LOLLIPOP_TYPE_ORDER if t in seen_types]
        type_order.extend(
            t for t in present_types if t not in _LOLLIPOP_TYPE_ORDER
        )
        for mut_type in type_order:
            group = [(x, r) for x, r in events if r['type'] == mut_type]
            fig.add_trace(
                go.Scatter(
                    x=[x for x, _ in group],
                    y=[100.0 * float(r['fraction']) for _, r in group],
                    mode='markers',
                    name=mut_type,
                    marker={
                        'color': TYPE_COLOURS.get(mut_type, OKABE_ITO[0]),
                        'size': 10,
                        'line': {'color': 'white', 'width': 1},
                    },
                    customdata=[
                        [
                            r['label'],
                            nt_label(int(r['pos']), r['ref'], r['alt']),
                            _gene_text(r),
                            r['n_samples'],
                            r['n_total'],
                        ]
                        for _, r in group
                    ],
                    hovertemplate=hover['mutation_hover'],
                ),
                row=mut_row,
                col=1,
            )

    fig.update_yaxes(
        range=[0, 108],
        tickvals=[0, 25, 50, 75, 100],
        ticksuffix='%',
        title='Samples carrying (%)',
        gridcolor='#E6E6E6',
        zeroline=False,
        row=mut_row,
        col=1,
    )

    if len(plotted_contigs) > 1:
        for b in [offsets[c] for c in plotted_contigs[1:]]:
            for r_idx in (mut_row, gene_row):
                if r_idx is None:
                    continue
                shapes.append(
                    {
                        'type': 'line',
                        'x0': b,
                        'x1': b,
                        'y0': 0,
                        'y1': 1,
                        'xref': _axis_ref('x', r_idx),
                        'yref': f'{_axis_ref("y", r_idx)} domain',
                        'opacity': 1,
                        'line': {
                            'color': NEUTRAL,
                            'width': 1,
                            'dash': 'dash',
                        },
                    }
                )
        if len(plotted_contigs) <= 12:
            dx = 0.005 * (hi - lo)
            mut_xref = _axis_ref('x', mut_row)
            mut_yref = _axis_ref('y', mut_row)
            for c in plotted_contigs:
                annotations.append(
                    {
                        'x': offsets[c] + dx,
                        'y': 104,
                        'xref': mut_xref,
                        'yref': mut_yref,
                        'text': c,
                        'showarrow': False,
                        'xanchor': 'left',
                        'yanchor': 'top',
                        'font': {'size': 10, 'color': NEUTRAL},
                    }
                )

    if gene_row is not None:
        gene_xref = _axis_ref('x', gene_row)
        gene_yref = _axis_ref('y', gene_row)
        label_x: list[float] = []
        label_y: list[float] = []
        label_txt: list[str] = []
        for g, x0, x1 in genes:
            g_row = int(g['row'])
            has_mut = g['has_mutation'] == '1'
            shapes.append(
                {
                    'type': 'rect',
                    'x0': x0,
                    'x1': x1,
                    'y0': -g_row - 0.35,
                    'y1': -g_row + 0.35,
                    'xref': gene_xref,
                    'yref': gene_yref,
                    'opacity': 1,
                    'fillcolor': '#CFE3F1' if has_mut else TRACK_BG,
                    'line': {
                        'color': '#4A90C2' if has_mut else '#BDBDBD',
                        'width': 1,
                    },
                    'layer': 'below',
                }
            )
            name = g['name']
            if name and len(name) * 7 <= 0.95 * (x1 - x0) / (hi - lo) * 900:
                label_x.append((x0 + x1) / 2)
                label_y.append(-g_row)
                label_txt.append(name)
        fig.add_trace(
            go.Scatter(
                x=[(x0 + x1) / 2 for _, x0, x1 in genes],
                y=[-int(g['row']) for g, _, _ in genes],
                mode='markers',
                marker={'size': 14, 'opacity': 0},
                customdata=[
                    [g['name'] or '\u2013', int(g['start']), int(g['end'])]
                    for g, _, _ in genes
                ],
                hovertemplate=hover['gene_hover'],
                showlegend=False,
            ),
            row=gene_row,
            col=1,
        )
        if label_txt:
            fig.add_trace(
                go.Scatter(
                    x=label_x,
                    y=label_y,
                    mode='text',
                    text=label_txt,
                    textfont={'size': 10, 'color': INK},
                    hoverinfo='skip',
                    showlegend=False,
                ),
                row=gene_row,
                col=1,
            )
        fig.update_yaxes(
            range=[-n_gene_rows + 0.5, 0.5],
            visible=False,
            fixedrange=True,
            row=gene_row,
            col=1,
        )

    fig.update_xaxes(range=[lo, hi], showgrid=False)
    for r_idx in range(1, len(row_px)):
        fig.update_xaxes(showticklabels=False, row=r_idx, col=1)
    x_title = (
        'Position along concatenated contigs (bp)'
        if len(plotted_contigs) > 1
        else 'Position (bp)'
    )
    fig.update_xaxes(
        title=x_title,
        tickformat=',',
        row=len(row_px),
        col=1,
    )
    fig.update_layout(
        template='simple_white',
        height=total_px + 90,
        font={'family': _FONT_FAMILY, 'size': 12, 'color': INK},
        margin={'l': 60, 'r': 20, 't': 70, 'b': 50},
        hovermode='closest',
        legend={
            'orientation': 'h',
            'x': 1,
            'xanchor': 'right',
            'y': 1.0,
            'yanchor': 'bottom',
        },
        hoverlabel={
            'bgcolor': 'white',
            'bordercolor': '#BDBDBD',
            'font': {'color': INK},
        },
        shapes=shapes,
        annotations=annotations,
    )
    return pio.to_html(
        fig,
        full_html=False,
        include_plotlyjs=include_plotlyjs,
        div_id='plot-lollipop',
        config=_plotly_config('mutations'),
    )


def _interactive_density(
    class_dir: Path, text: dict, include_plotlyjs: bool
) -> str | None:
    rows = _read_tsv(class_dir / 'plots' / 'density.tsv')
    if rows is None:
        return None
    import plotly.graph_objects as go
    import plotly.io as pio

    vcf_path = class_dir / 'mutations.vcf'
    contig_lengths = (
        _read_contig_lengths(vcf_path) if vcf_path.is_file() else {}
    )
    fig = go.Figure()
    for contig, length in contig_lengths.items():
        fig.add_trace(
            go.Bar(
                orientation='h',
                base=0,
                x=[length],
                y=[contig],
                width=0.5,
                marker={'color': TRACK_BG},
                hoverinfo='skip',
                showlegend=False,
            )
        )

    by_contig: dict[str, list[dict[str, str]]] = {}
    values: list[float] = []
    for row in rows:
        val = float(row['density_per_kb'])
        if val <= 0.0:
            continue
        by_contig.setdefault(row['contig'], []).append(row)
        values.append(val)
    max_val = max(values) if values else 1.0
    hover_tpl = text['interactive']['density_hover']

    for idx, (contig, group) in enumerate(by_contig.items()):
        fig.add_trace(
            go.Bar(
                orientation='h',
                base=[int(r['start0']) for r in group],
                x=[int(r['end0']) - int(r['start0']) for r in group],
                y=[contig] * len(group),
                width=0.5,
                showlegend=False,
                marker={
                    'color': [float(r['density_per_kb']) for r in group],
                    'colorscale': _SEQ_COLORSCALE,
                    'cmin': 0.0,
                    'cmax': max_val,
                    'showscale': idx == 0,
                    'colorbar': {
                        'thickness': 10,
                        'len': 1.0,
                        'y': 0.5,
                        'yanchor': 'middle',
                        'outlinewidth': 0,
                        'title': 'Density (sites per kb)',
                    },
                },
                customdata=[
                    [
                        contig,
                        int(r['start0']),
                        int(r['end0']),
                        float(r['density_per_kb']),
                    ]
                    for r in group
                ],
                hovertemplate=hover_tpl,
            )
        )

    contig_index = {name: idx for idx, name in enumerate(contig_lengths)}
    hotspots = _read_tsv(class_dir / 'hotspots.tsv') or []
    shapes = []
    for hs in hotspots:
        contig = hs['contig']
        if contig not in contig_index:
            continue
        y_val = contig_index[contig] + 0.38
        base_w = (
            HIGH_WIDTH
            if hs['confidence'] == 'high_confidence'
            else POSSIBLE_WIDTH
        )
        shapes.append(
            {
                'type': 'line',
                'x0': int(hs['start0']),
                'x1': int(hs['end0']),
                'y0': y_val,
                'y1': y_val,
                'opacity': 1,
                'line': {'color': INK, 'width': base_w * 1.5},
            }
        )

    max_len = max(contig_lengths.values(), default=1)
    fig.update_layout(
        template='simple_white',
        barmode='overlay',
        height=min(700, max(260, 140 + 40 * len(contig_lengths))),
        font={'family': _FONT_FAMILY, 'size': 12, 'color': INK},
        margin={'l': 60, 'r': 20, 't': 40, 'b': 50},
        hovermode='closest',
        hoverlabel={
            'bgcolor': 'white',
            'bordercolor': '#BDBDBD',
            'font': {'color': INK},
        },
        xaxis={
            'title': 'Position (bp)',
            'tickformat': ',',
            'range': [0, max_len],
        },
        yaxis={
            'title': 'Contig (name)',
            'categoryorder': 'array',
            'categoryarray': list(contig_lengths),
        },
        shapes=shapes,
    )
    return pio.to_html(
        fig,
        full_html=False,
        include_plotlyjs=include_plotlyjs,
        div_id='plot-density',
        config=_plotly_config('density'),
    )


def _format_date(raw: str) -> str:
    if not raw:
        return raw
    try:
        dt = datetime.fromisoformat(raw)
    except ValueError:
        return raw
    return f'{dt:%Y-%m-%d %H:%M} UTC'


def _read_tsv(path: Path) -> list[dict[str, str]] | None:
    if not path.is_file():
        return None
    with path.open('r', encoding='utf-8', newline='') as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


def _read_svg(path: Path, prefix: str) -> str | None:
    if not path.is_file():
        return None
    text = path.read_text(encoding='utf-8')
    text = _XML_RE.sub('', text, count=1)
    text = _DOCTYPE_RE.sub('', text, count=1)
    text = _SVG_ID_RE.sub(rf'id="{prefix}-\1"', text)
    text = _SVG_HREF_RE.sub(rf'\1="#{prefix}-\2"', text)
    text = _SVG_URL_RE.sub(rf'url(#{prefix}-\1)', text)
    return text.strip()


def _resolve_dotted(data: dict, path: str):
    cur = data
    for part in path.split('.'):
        if not isinstance(cur, dict) or part not in cur:
            return None
        cur = cur[part]
    return cur


def _count_mutations(
    rows: list[dict[str, str]] | None, annotated: bool
) -> dict[str, int]:
    n_snp = 0
    n_ins = 0
    n_del = 0
    n_nonsyn = 0
    n_syn = 0
    nonsyn_genes: set[str] = set()
    for row in rows or ():
        mut_type = row.get('type', '')
        if mut_type == 'SNP':
            n_snp += 1
        elif mut_type == 'INS':
            n_ins += 1
        elif mut_type == 'DEL':
            n_del += 1
        if not annotated:
            continue
        aa = row.get('aa_change', '')
        items = [item for item in aa.split(';') if item]
        if not items:
            continue
        if all(_is_synonymous(item) for item in items):
            n_syn += 1
        else:
            n_nonsyn += 1
            for item in items:
                if ':' in item:
                    nonsyn_genes.add(item.split(':', 1)[0])
    return {
        'n_snp': n_snp,
        'n_ins': n_ins,
        'n_del': n_del,
        'n_nonsyn': n_nonsyn,
        'n_syn': n_syn,
        'n_genes': len(nonsyn_genes),
    }


def _summary_context(
    run: dict, text: dict, mut_counts: dict[str, int], annotated: bool
) -> dict:
    sec = text['summary']
    fields = sec['fields']
    rows = []
    for field in _SUMMARY_FIELDS:
        value = _resolve_dotted(run, field)
        if value is not None:
            rows.append(
                {'field': field, 'label': fields[field], 'value': str(value)}
            )
    counts = run.get('counts', {})
    parts = [
        sec['sentence'].format_map(
            {
                'n_samples': counts.get('n_samples', 0),
                'class_name': run.get('class', ''),
                'n_events': counts.get('n_events', 0),
                'n_snp': mut_counts['n_snp'],
                'n_ins': mut_counts['n_ins'],
                'n_del': mut_counts['n_del'],
            }
        )
    ]
    if annotated:
        parts.append(sec['protein_sentence'].format_map(mut_counts))
    density = run.get('density')
    if isinstance(density, dict) and 'n_islands' in density:
        n_islands = density['n_islands']
        if n_islands == 0:
            parts.append(sec['hotspot_none'])
        elif n_islands == 1:
            parts.append(sec['hotspot_one'])
        else:
            parts.append(
                sec['hotspot_many'].format_map({'n_islands': n_islands})
            )
    tiles_text = text['tiles']
    k_sel = run.get('k_selection', {})
    k_mode = k_sel.get('mode', 'fixed')
    k_mode_word = text['k_mode'].get(k_mode, k_mode)
    tiles: list[dict[str, str | None]] = []
    n_samples = _resolve_dotted(run, 'counts.n_samples')
    if n_samples is not None:
        tiles.append(
            {
                'field': 'counts.n_samples',
                'value': str(n_samples),
                'label': tiles_text['samples'],
                'note': None,
            }
        )
    n_events = _resolve_dotted(run, 'counts.n_events')
    if n_events is not None:
        tiles.append(
            {
                'field': 'counts.n_events',
                'value': str(n_events),
                'label': tiles_text['mutations'],
                'note': tiles_text['mutations_note'].format_map(mut_counts),
            }
        )
    if annotated:
        tiles.append(
            {
                'field': None,
                'value': str(mut_counts['n_nonsyn']),
                'label': tiles_text['protein'],
                'note': tiles_text['protein_note'].format_map(mut_counts),
            }
        )
    n_islands_val = _resolve_dotted(run, 'density.n_islands')
    if n_islands_val is not None:
        tiles.append(
            {
                'field': 'density.n_islands',
                'value': str(n_islands_val),
                'label': tiles_text['hotspots'],
                'note': None,
            }
        )
    k_val = _resolve_dotted(run, 'k_selection.value')
    if k_val is not None:
        tiles.append(
            {
                'field': 'k_selection.value',
                'value': str(k_val),
                'label': tiles_text['k'],
                'note': k_mode_word,
            }
        )
    n_exclusive = _resolve_dotted(run, 'counts.n_exclusive')
    if n_exclusive is not None:
        tiles.append(
            {
                'field': 'counts.n_exclusive',
                'value': str(n_exclusive),
                'label': tiles_text['exclusive'],
                'note': None,
            }
        )
    return {
        'heading': sec['heading'],
        'sentence': ' '.join(parts),
        'tiles': tiles,
        'details_label': sec['details_label'],
        'metric_header': sec['metric_header'],
        'value_header': sec['value_header'],
        'rows': rows,
    }


def _kmers_context(run: dict, plots_dir: Path, text: dict) -> dict:
    sec = text['kmers']
    k_sel = run.get('k_selection', {})
    mode = k_sel.get('mode', 'fixed')
    mode_word = text['k_mode'].get(mode, mode)
    value = k_sel.get('value', '')
    reason = k_sel.get('reason')
    if mode == 'auto' and reason:
        k_text = sec['k_auto'].format_map(
            {'value': value, 'mode': mode_word, 'reason': reason}
        )
    else:
        k_text = sec['k_fixed'].format_map({'value': value, 'mode': mode_word})
    counts = run.get('counts', {})
    threshold_text = sec['threshold'].format_map(
        {
            'threshold': counts.get('threshold', 0),
            'n_informative': counts.get('n_informative', 0),
            'n_exclusive': counts.get('n_exclusive', 0),
            'n_shared_informative': counts.get('n_shared_informative', 0),
        }
    )
    n_rescued = counts.get('n_rescued', 0)
    if n_rescued > 0:
        threshold_text += ' ' + sec['rescued'].format_map(
            {
                'n_rescued': n_rescued,
                'max_ambiguous_samples': counts.get(
                    'max_ambiguous_samples', 0
                ),
            }
        )
    return {
        'heading': sec['heading'],
        'lead': sec['lead'],
        'k_text': k_text,
        'threshold_text': threshold_text,
        'svg': _read_svg(plots_dir / 'threshold.svg', 'threshold'),
        'plot_caption': sec['plot_caption'],
        'plot_unavailable': sec['plot_unavailable'],
    }


def _mutations_context(
    class_dir: Path,
    plots_dir: Path,
    run: dict,
    text: dict,
    all_rows: list[dict[str, str]] | None,
    annotated: bool,
    interactive: bool = False,
) -> dict:
    sec = text['mutations']
    counts = run.get('counts', {})
    counts_text = sec['counts'].format_map(
        {
            'n_events': counts.get('n_events', 0),
            'n_signals': counts.get('n_signals', 0),
            'n_unplaced': counts.get('n_unplaced', 0),
        }
    )
    html = None
    svg = None
    if interactive:
        html = _interactive_lollipop(class_dir, text, include_plotlyjs=True)
    if html is None:
        svg = _read_svg(plots_dir / 'lollipop.svg', 'lollipop')
    plot_notice = None
    if html is None and svg is None:
        if plots_dir.is_dir():
            plot_notice = sec['lollipop_omitted']
        else:
            plot_notice = sec['plot_unavailable']
    show_contig = bool(all_rows) and len({r['contig'] for r in all_rows}) > 1
    shown_rows = None
    showing_text = ''
    if all_rows is not None:
        shown_rows = []
        for r in all_rows[:_MUTATION_LIMIT]:
            pos = int(r['pos'])
            mut_type = r['type']
            pct = 100.0 * float(r['fraction'])
            n_samples = r['n_samples']
            n_total = r['n_total']
            pct_text = '100%' if n_samples == n_total else f'{pct:.1f}%'
            aa_items = [
                item for item in r.get('aa_change', '').split(';') if item
            ]
            shown_rows.append(
                {
                    'nucleotide': nt_label(pos, r['ref'], r['alt']),
                    'protein': ', '.join(aa_items),
                    'gene': r.get('gene', ''),
                    'product': r.get('product', ''),
                    'type': mut_type,
                    'colour': TYPE_COLOURS.get(mut_type, OKABE_ITO[0]),
                    'contig': r['contig'],
                    'position': f'{pos:,}',
                    'bar_width': f'{pct:.1f}%',
                    'samples_text': f'{n_samples} / {n_total} ({pct_text})',
                }
            )
        showing_text = sec['showing'].format_map(
            {'shown': len(shown_rows), 'total': len(all_rows)}
        )
    return {
        'heading': sec['heading'],
        'lead': sec['lead'],
        'counts_text': counts_text,
        'html': html,
        'svg': svg,
        'lollipop_caption': sec['lollipop_caption'],
        'plot_notice': plot_notice,
        'rows': shown_rows,
        'annotated': annotated,
        'show_contig': show_contig,
        'showing_text': showing_text,
        'columns': sec['columns'],
        'table_unavailable': sec['table_unavailable'],
        'none_text': sec['none'],
    }


def _distribution_context(
    class_dir: Path,
    plots_dir: Path,
    text: dict,
    interactive: bool = False,
    include_plotlyjs: bool = True,
) -> dict:
    sec = text['distribution']
    names = ('density', 'rainfall', 'samples')
    figures = []
    for name in names:
        html = None
        svg = None
        if interactive and name == 'density':
            html = _interactive_density(
                class_dir, text, include_plotlyjs=include_plotlyjs
            )
        if html is None:
            svg = _read_svg(plots_dir / f'{name}.svg', name)
        figures.append(
            {
                'html': html,
                'svg': svg,
                'caption': sec[f'{name}_caption'],
                'unavailable': sec[f'{name}_unavailable'],
            }
        )
    return {
        'heading': sec['heading'],
        'lead': sec['lead'],
        'figures': figures,
    }


def _hotspots_context(class_dir: Path, run: dict, text: dict) -> dict:
    sec = text['hotspots']
    density = run.get('density')
    summary_text = None
    nb_fallback_text = None
    if isinstance(density, dict):
        summary_text = sec['summary'].format_map(
            {
                'window': density.get('window', ''),
                'n_windows': density.get('n_windows', 0),
                'n_masked': density.get('n_masked', 0),
                'model': density.get('model', ''),
            }
        )
        if density.get('nb_fallback'):
            nb_fallback_text = sec['nb_fallback']
    raw_genes = _read_tsv(class_dir / 'plots' / 'lollipop_genes.tsv')
    conf_words = sec['confidence_words']
    raw_rows = _read_tsv(class_dir / 'hotspots.tsv')
    rows = None
    if raw_rows is not None:
        rows = []
        for r in raw_rows:
            contig = r['contig']
            start0 = int(r['start0'])
            end0 = int(r['end0'])
            q_nb = r['q_nb']
            conf = r['confidence']
            genes_text = '\u2013'
            if raw_genes is not None:
                hit = [
                    g['name']
                    for g in raw_genes
                    if g['contig'] == contig
                    and int(g['start']) <= end0
                    and int(g['end']) >= start0 + 1
                    and g['name']
                ]
                if hit:
                    genes_text = ', '.join(hit)
            rows.append(
                {
                    'location': f'{contig}:{start0 + 1:,}-{end0:,}',
                    'length': f'{end0 - start0:,}',
                    'n_sites': r['n_sites'],
                    'fold': f'{float(r["fold"]):.1f}\u00d7',
                    'q_poisson': r['q_poisson'],
                    'q_nb': q_nb if q_nb else '\u2013',
                    'confidence': conf_words.get(conf, conf),
                    'genes': genes_text,
                }
            )
    return {
        'heading': sec['heading'],
        'lead': sec['lead'],
        'summary_text': summary_text,
        'nb_fallback_text': nb_fallback_text,
        'rows': rows,
        'show_genes': raw_genes is not None,
        'columns': sec['columns'],
        'unavailable': sec['unavailable'],
        'none_text': sec['none'],
    }


def _sufficiency_context(
    class_dir: Path, plots_dir: Path, run: dict, text: dict
) -> dict:
    sec = text['sufficiency']
    stab = run.get('stability')
    pool_text = None
    if isinstance(stab, dict):
        pool_text = sec['pool'].format_map(
            {'pool': stab.get('pool', 0), 'scale': stab.get('scale', 1.0)}
        )
    raw = _read_tsv(class_dir / 'stability.tsv')
    rows: list[dict[str, str]] = []
    verdict = None
    if raw:
        grouped: dict[int, list[float]] = defaultdict(list)
        for row in raw:
            n_val = int(row['n_samples'])
            grouped[n_val].append(float(row['jaccard_to_full']))
        sorted_ns = sorted(grouped)
        reached_n: int | None = None
        for n_val in sorted_ns:
            vals = grouped[n_val]
            mean_j = sum(vals) / len(vals)
            rows.append(
                {'n_samples': str(n_val), 'mean_jaccard': f'{mean_j:.3f}'}
            )
            if reached_n is None and mean_j >= 0.95:
                reached_n = n_val
        if reached_n is not None:
            verdict = sec['reached'].format_map({'n': reached_n})
        elif sorted_ns:
            verdict = sec['not_reached'].format_map({'n': sorted_ns[-1]})
    return {
        'heading': sec['heading'],
        'lead': sec['lead'],
        'pool_text': pool_text,
        'svg': _read_svg(plots_dir / 'stability.svg', 'stability'),
        'plot_caption': sec['plot_caption'],
        'plot_unavailable': sec['plot_unavailable'],
        'verdict': verdict,
        'details_label': sec['details_label'],
        'rows': rows,
        'columns': sec['columns'],
        'unavailable': sec['unavailable'],
    }


def _classification_context(class_dir: Path, text: dict) -> dict | None:
    path = class_dir / 'classification.json'
    if not path.is_file():
        return None
    sec = text['classification']
    data = json.loads(path.read_text(encoding='utf-8'))
    rows = None
    raw = None
    if isinstance(data, dict):
        rows = [(k, json.dumps(data[k])) for k in sorted(data)]
    else:
        raw = json.dumps(data, indent=2)
    return {
        'heading': sec['heading'],
        'key_header': sec['key_header'],
        'value_header': sec['value_header'],
        'rows': rows,
        'raw': raw,
    }


def _methods_context(run: dict, text: dict) -> dict:
    sec = text['methods']
    params = run.get('parameters', {})
    strand_key = params.get('strand', '')
    freq_key = params.get('frequency', '')
    k_val = run.get('k_selection', {}).get('value', '')
    threshold = run.get('counts', {}).get('threshold', '')
    paragraph = sec['paragraph'].format_map(
        {
            'k': k_val,
            'strand': text['strand'].get(strand_key, strand_key),
            'frequency': text['frequency'].get(freq_key, freq_key),
            'threshold': threshold,
            'citation': sec['citation'],
        }
    )
    return {'heading': sec['heading'], 'paragraph': paragraph}


def _parameters_context(run: dict, text: dict) -> dict:
    sec = text['parameters']
    params = run.get('parameters', {})
    rows = [(key, json.dumps(params[key])) for key in sorted(params)]
    inputs_data = run.get('inputs', {})
    inputs = []
    ref = inputs_data.get('reference')
    if isinstance(ref, dict):
        inputs.append(
            {
                'label': sec['reference_label'],
                'path': ref.get('path', ''),
                'sha256': ref.get('sha256', ''),
            }
        )
    samples = inputs_data.get('samples', {})
    for entry in samples.get('files', []):
        inputs.append(
            {
                'label': sec['sample_label'],
                'path': entry.get('path', ''),
                'sha256': entry.get('sha256', ''),
            }
        )
    ann = inputs_data.get('annotation')
    if isinstance(ann, dict):
        inputs.append(
            {
                'label': sec['annotation_label'],
                'path': ann.get('path', ''),
                'sha256': ann.get('sha256', ''),
            }
        )
    return {
        'heading': sec['heading'],
        'lead': sec['lead'],
        'details_label': sec['details_label'],
        'param_header': sec['param_header'],
        'value_header': sec['value_header'],
        'input_header': sec['input_header'],
        'path_header': sec['path_header'],
        'sha_header': sec['sha_header'],
        'rows': rows,
        'inputs': inputs,
    }


def build_report(
    class_dir: Path, out: Path | None = None, interactive: bool = True
) -> Path:
    """Build HTML report for one class."""
    class_dir = Path(class_dir)
    out_path = class_dir / 'report.html' if out is None else Path(out)
    run = json.loads((class_dir / 'run.json').read_text(encoding='utf-8'))
    text = tomllib.loads(
        (_TEMPLATES / 'text.toml').read_text(encoding='utf-8')
    )
    css = (_STATIC / 'report.css').read_text(encoding='utf-8')
    logo_raw = (_STATIC / 'logo.png').read_bytes()
    logo_b64 = base64.b64encode(logo_raw).decode('ascii')
    logo_src = f'data:image/png;base64,{logo_b64}'
    plots_dir = class_dir / 'plots'
    annotated = isinstance(run.get('inputs', {}).get('annotation'), dict)
    mut_rows = _read_tsv(class_dir / 'mutations.tsv')
    mut_counts = _count_mutations(mut_rows, annotated)
    use_interactive = interactive and plotly_available()
    mutations = _mutations_context(
        class_dir,
        plots_dir,
        run,
        text,
        all_rows=mut_rows,
        annotated=annotated,
        interactive=use_interactive,
    )
    distribution = _distribution_context(
        class_dir,
        plots_dir,
        text,
        interactive=use_interactive,
        include_plotlyjs=mutations['html'] is None,
    )
    classification = _classification_context(class_dir, text)
    nav = [
        {'id': sec_id, 'label': text[sec_id]['heading']}
        for sec_id in _SECTION_IDS
        if sec_id != 'classification' or classification is not None
    ]
    warnings = [
        w for w in run.get('warnings', []) if w.startswith('low confidence')
    ]
    banner = None
    if warnings:
        banner = {'lead': text['banner']['lead'], 'warnings': warnings}
    hdr = text['header']
    version = run.get('version', '')
    date = _format_date(run.get('started', ''))
    class_name = run.get('class', '')
    header = {
        'tool': hdr['tool'],
        'eyebrow': hdr['eyebrow'],
        'tagline': hdr['tagline'],
        'logo_src': logo_src,
        'logo_alt': hdr['logo_alt'],
        'version_label': hdr['version_label'],
        'date_label': hdr['date_label'],
        'command_label': hdr['command_label'],
        'class_label': hdr['class_label'],
        'nav_label': hdr['nav_label'],
        'version': version,
        'date': date,
        'command': run.get('command', ''),
        'class_name': class_name,
    }
    page_title = text['page']['title'].format_map({'class_name': class_name})
    ftr = text['footer']
    footer = {
        'generated': ftr['generated'].format_map(
            {'version': version, 'date': date}
        ),
        'cite': ftr['cite'].format_map(
            {'citation': text['methods']['citation']}
        ),
    }
    env = Environment(
        loader=FileSystemLoader(_TEMPLATES),
        autoescape=True,
        keep_trailing_newline=True,
    )
    template = env.get_template('report.html.j2')
    html = template.render(
        page={'title': page_title},
        css=css,
        header=header,
        nav=nav,
        banner=banner,
        summary=_summary_context(run, text, mut_counts, annotated),
        kmers=_kmers_context(run, plots_dir, text),
        mutations=mutations,
        distribution=distribution,
        hotspots=_hotspots_context(class_dir, run, text),
        sufficiency=_sufficiency_context(class_dir, plots_dir, run, text),
        classification=classification,
        methods=_methods_context(run, text),
        parameters=_parameters_context(run, text),
        footer=footer,
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(html, encoding='utf-8')
    return out_path
