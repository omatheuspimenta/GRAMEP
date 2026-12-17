"""Build HTML report for one class."""

import csv
import importlib.util
import json
import re
import tomllib
from collections import defaultdict
from pathlib import Path

from jinja2 import Environment, FileSystemLoader

from gramep.plots import TYPE_COLOURS

_HERE = Path(__file__).resolve().parent
_TEMPLATES = _HERE / 'templates'
_STATIC = _HERE / 'static'
_XML_RE = re.compile(r'^\s*<\?xml[^?]*\?>\s*', re.IGNORECASE)
_DOCTYPE_RE = re.compile(r'^\s*<!DOCTYPE[^>]*>\s*', re.IGNORECASE)
_SVG_ID_RE = re.compile(r'\bid="([^"]+)"')
_SVG_HREF_RE = re.compile(r'((?:xlink:)?href)="#([^"]+)"')
_SVG_URL_RE = re.compile(r'url\(#([^)]+)\)')
_MUTATION_LIMIT = 100
_SUMMARY_FIELDS = (
    'counts.n_samples',
    'k_selection.value',
    'counts.threshold',
    'counts.n_informative',
    'counts.n_exclusive',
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


def _interactive_lollipop(
    tsv_path: Path, include_plotlyjs: bool
) -> str | None:
    rows = _read_tsv(tsv_path)
    if rows is None:
        return None
    import plotly.graph_objects as go
    import plotly.io as pio

    fig = go.Figure()
    if rows:
        stem_x: list[int | None] = []
        stem_y: list[float | None] = []
        by_type: dict[str, list[dict[str, str]]] = {}
        for row in rows:
            pos = int(row['pos'])
            frac = float(row['fraction'])
            stem_x.extend([pos, pos, None])
            stem_y.extend([0.0, frac, None])
            by_type.setdefault(row['type'], []).append(row)
        fig.add_trace(
            go.Scatter(
                x=stem_x,
                y=stem_y,
                mode='lines',
                line={'color': '#888888'},
                showlegend=False,
            )
        )
        for mut_type, group in by_type.items():
            fig.add_trace(
                go.Scatter(
                    x=[int(r['pos']) for r in group],
                    y=[float(r['fraction']) for r in group],
                    mode='markers',
                    name=mut_type,
                    marker={'color': TYPE_COLOURS.get(mut_type, '#E69F00')},
                    text=[
                        f'{r["contig"]}:{r["pos"]} {r["ref"]}>{r["alt"]}'
                        for r in group
                    ],
                )
            )
    fig.update_layout(
        template='simple_white',
        xaxis_title='Position (bp)',
        yaxis_title='Samples carrying (fraction)',
        yaxis={'range': [0.0, 1.05]},
    )
    return pio.to_html(
        fig,
        full_html=False,
        include_plotlyjs=include_plotlyjs,
        div_id='plot-lollipop',
        config={'displaylogo': False},
    )


def _interactive_density(
    tsv_path: Path, hotspots_path: Path, include_plotlyjs: bool
) -> str | None:
    rows = _read_tsv(tsv_path)
    if rows is None:
        return None
    import plotly.graph_objects as go
    import plotly.io as pio

    by_contig: dict[str, list[dict[str, str]]] = {}
    values: list[float] = []
    for row in rows:
        by_contig.setdefault(row['contig'], []).append(row)
        values.append(float(row['density_per_kb']))
    max_val = max(values) if values and max(values) > 0.0 else 1.0

    fig = go.Figure()
    for idx, (contig, group) in enumerate(by_contig.items()):
        fig.add_trace(
            go.Bar(
                orientation='h',
                base=[int(r['start0']) for r in group],
                x=[int(r['end0']) - int(r['start0']) for r in group],
                y=[contig] * len(group),
                showlegend=False,
                marker={
                    'color': [float(r['density_per_kb']) for r in group],
                    'colorscale': 'Viridis',
                    'cmin': 0.0,
                    'cmax': max_val,
                    'showscale': idx == 0,
                    'colorbar': {'title': 'Density (sites per kb)'},
                },
            )
        )

    contig_index = {name: idx for idx, name in enumerate(by_contig)}
    hotspots = _read_tsv(hotspots_path) or []
    shapes = []
    for hs in hotspots:
        contig = hs['contig']
        if contig not in contig_index:
            continue
        y_val = contig_index[contig] + 0.45
        width = 2.5 if hs['confidence'] == 'high_confidence' else 1.0
        shapes.append(
            {
                'type': 'line',
                'x0': int(hs['start0']),
                'x1': int(hs['end0']),
                'y0': y_val,
                'y1': y_val,
                'line': {'color': '#000000', 'width': width},
            }
        )

    fig.update_layout(
        template='simple_white',
        barmode='overlay',
        xaxis_title='Position (bp)',
        yaxis_title='Contig (name)',
        shapes=shapes,
    )
    return pio.to_html(
        fig,
        full_html=False,
        include_plotlyjs=include_plotlyjs,
        div_id='plot-density',
        config={'displaylogo': False},
    )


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


def _summary_context(run: dict, text: dict) -> dict:
    sec = text['summary']
    fields = sec['fields']
    rows = []
    for field in _SUMMARY_FIELDS:
        value = _resolve_dotted(run, field)
        if value is not None:
            rows.append(
                {'field': field, 'label': fields[field], 'value': str(value)}
            )
    intro = sec['intro'].format_map({'class_name': run.get('class', '')})
    return {
        'heading': sec['heading'],
        'intro': intro,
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
    return {
        'heading': sec['heading'],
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
        html = _interactive_lollipop(
            plots_dir / 'lollipop.tsv', include_plotlyjs=True
        )
    if html is None:
        svg = _read_svg(plots_dir / 'lollipop.svg', 'lollipop')
    plot_notice = None
    if html is None and svg is None:
        if plots_dir.is_dir():
            plot_notice = sec['lollipop_omitted']
        else:
            plot_notice = sec['plot_unavailable']
    all_rows = _read_tsv(class_dir / 'mutations.tsv')
    shown_rows = None if all_rows is None else all_rows[:_MUTATION_LIMIT]
    showing_text = ''
    if all_rows is not None and shown_rows is not None:
        showing_text = sec['showing'].format_map(
            {'shown': len(shown_rows), 'total': len(all_rows)}
        )
    return {
        'heading': sec['heading'],
        'counts_text': counts_text,
        'html': html,
        'svg': svg,
        'lollipop_caption': sec['lollipop_caption'],
        'plot_notice': plot_notice,
        'rows': shown_rows,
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
                plots_dir / 'density.tsv',
                class_dir / 'hotspots.tsv',
                include_plotlyjs=include_plotlyjs,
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
    return {'heading': sec['heading'], 'figures': figures}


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
    rows = _read_tsv(class_dir / 'hotspots.tsv')
    return {
        'heading': sec['heading'],
        'summary_text': summary_text,
        'nb_fallback_text': nb_fallback_text,
        'rows': rows,
        'columns': sec['columns'],
        'unavailable': sec['unavailable'],
        'none_text': sec['none'],
    }


def _sufficiency_context(class_dir: Path, run: dict, text: dict) -> dict:
    sec = text['sufficiency']
    stab = run.get('stability')
    pool_text = None
    if isinstance(stab, dict):
        pool_text = sec['pool'].format_map(
            {'pool': stab.get('pool', 0), 'scale': stab.get('scale', 1.0)}
        )
    raw = _read_tsv(class_dir / 'stability.tsv')
    rows: list[dict[str, str]] = []
    if raw:
        grouped: dict[int, list[float]] = defaultdict(list)
        for row in raw:
            n_val = int(row['n_samples'])
            grouped[n_val].append(float(row['jaccard_to_full']))
        for n_val in sorted(grouped):
            vals = grouped[n_val]
            mean_j = sum(vals) / len(vals)
            rows.append(
                {'n_samples': str(n_val), 'mean_jaccard': f'{mean_j:.3f}'}
            )
    return {
        'heading': sec['heading'],
        'pool_text': pool_text,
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
    plots_dir = class_dir / 'plots'
    use_interactive = interactive and plotly_available()
    mutations = _mutations_context(
        class_dir, plots_dir, run, text, interactive=use_interactive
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
    header = {
        'tool': hdr['tool'],
        'version_label': hdr['version_label'],
        'date_label': hdr['date_label'],
        'command_label': hdr['command_label'],
        'class_label': hdr['class_label'],
        'nav_label': hdr['nav_label'],
        'version': run.get('version', ''),
        'started': run.get('started', ''),
        'command': run.get('command', ''),
        'class_name': run.get('class', ''),
    }
    env = Environment(
        loader=FileSystemLoader(_TEMPLATES),
        autoescape=True,
        keep_trailing_newline=True,
    )
    template = env.get_template('report.html.j2')
    html = template.render(
        page=text['page'],
        css=css,
        header=header,
        nav=nav,
        banner=banner,
        summary=_summary_context(run, text),
        kmers=_kmers_context(run, plots_dir, text),
        mutations=mutations,
        distribution=distribution,
        hotspots=_hotspots_context(class_dir, run, text),
        sufficiency=_sufficiency_context(class_dir, run, text),
        classification=classification,
        methods=_methods_context(run, text),
        parameters=_parameters_context(run, text),
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(html, encoding='utf-8')
    return out_path
