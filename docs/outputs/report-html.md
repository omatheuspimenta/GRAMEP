# report.html

`get-mutations` writes `report.html` under `<save-path>/<class>/`. It is a single self-contained HTML file with no external resources.

- With the `interactive` extra installed, figures are embedded as interactive Plotly charts.
- With `--no-interactive` or without the `interactive` extra, figures are embedded as static SVG images.
- When `run.json` contains a `low confidence: ...` warning, a low-confidence banner appears at the top of the report.

## Example

```html
<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <title>GRAMEP report</title>
```
