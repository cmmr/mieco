# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""A result as a visualization: a page with its tables, the figure that mieco draws of it, and the result itself."""

import html
import os

import mieco

from ._convert import write_table

STYLE = """
body { font: 15px/1.5 system-ui, sans-serif; color: #222; margin: 2em auto; max-width: 70em; padding: 0 1em }
table { border-collapse: collapse; margin: .5em 0 1.5em; font-size: 14px }
th, td { padding: .25em .8em; border-bottom: 1px solid #ddd; text-align: right }
th { border-bottom: 2px solid #888 } th:first-child, td:first-child { text-align: left }
.wide { overflow-x: auto } .note { color: #666 } svg { max-width: 100%; height: auto }
"""
MOST = 200  # rows of a table that are shown


def cell(v):
    if v is None or v != v:
        return ""
    if isinstance(v, bool):
        return "yes" if v else "no"
    return html.escape(f"{v:.4g}" if isinstance(v, float) else str(v))


def draw(output_dir, figure, formats):
    """The figure for the page, and its files."""
    for f in formats:
        figure.save(os.path.join(output_dir, f"figure.{f}"))
    with open(os.path.join(output_dir, "figure.svg"), encoding="utf-8") as f:
        svg = f.read().split("?>")[-1]
    files = ", ".join(f"<a href='figure.{f}'>{f.upper()}</a>" for f in formats[1:])
    return [svg, "<p><a href='figure.svg'>The figure</a>" + (f", also as {files}" if files else "") + "</p>"]


def write(output_dir, result, about, said=(), called=""):
    """The page of a result; or of a figure, of what a function (``called`` so) makes of a table, and that table."""
    figure = result if isinstance(result, mieco.Figure) else None
    result = result if figure is None else figure.table
    name, title = result.fn, (called if figure else result.title) or about
    out = [f"<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'><title>{html.escape(title)}</title><style>{STYLE}</style></head><body>"]
    out += [f"<h1>{html.escape(title)}</h1>", f"<p>{html.escape(about)}</p>"]
    out += [f"<p class='note'>{html.escape(s)}</p>" for s in said]
    if figure:
        out += draw(output_dir, figure, ["svg", "pdf", "png"])
    elif result.plots:
        try:
            out += draw(output_dir, result.plot(), ["svg"])
        except mieco.NotNativeError:
            pass  # R's mieco draws it.
    for part in result.parts or [None]:
        try:
            table = result.to_dict(part)
        except mieco.Error:
            continue
        file = f"{part or 'table'}.tsv"
        rows = list(zip(*table.values()))
        write_table(table, os.path.join(output_dir, file))
        out.append(f"<h2>{html.escape((part or 'table').replace('_', ' '))}</h2><div class='wide'><table>")
        out.append("<tr>" + "".join(f"<th>{html.escape(c)}</th>" for c in table) + "</tr>")
        out += ["<tr>" + "".join(f"<td>{cell(v)}</td>" for v in row) + "</tr>" for row in rows[:MOST]]
        more = f"The first {MOST} of {len(rows)} rows. " if len(rows) > MOST else ""
        out.append(f"</table></div><p>{more}<a href='{file}'>{file}</a></p>")
    result.save(os.path.join(output_dir, "result.moxi"))
    out.append(
        f"<p class='note'>Made by <code>{name}()</code> of mieco {mieco.__version__}. "
        "<a href='result.moxi'>result.moxi</a> is the whole result, for R, Python and the command line.</p></body></html>"
    )
    with open(os.path.join(output_dir, "index.html"), "w", encoding="utf-8") as f:
        f.write("\n".join(out))
