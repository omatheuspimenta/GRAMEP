# Installation

GRAMEP requires Python 3.14 or newer.

## Standard installation

Install GRAMEP from PyPI:

```bash
pip install gramep
```

## Interactive report support

To include interactive Plotly figures in `report.html`, install the `interactive` extra:

```bash
pip install "gramep[interactive]"
```

Without this extra, `get-mutations` embeds static SVG figures in the report.

## Building from source

Building from source requires a Rust toolchain and `uv`.

```bash
uv sync --extra dev
uv run maturin develop --release
```
