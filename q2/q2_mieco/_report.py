# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""A result as a visualization: a page with its tables, the figure that mieco draws of it, and the result itself."""

import html
import os

import mieco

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


def write(output_dir, result, about, said=()):
    name, title = result.fn, result.title or about
    out = [f"<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'><title>{html.escape(title)}</title><style>{STYLE}</style></head><body>"]
    out += [f"<h1>{html.escape(title)}</h1>", f"<p>{html.escape(about)}</p>"]
    out += [f"<p class='note'>{html.escape(s)}</p>" for s in said]
    if result.plots:
        try:
            result.plot().save(os.path.join(output_dir, "figure.svg"))
            with open(os.path.join(output_dir, "figure.svg"), encoding="utf-8") as f:
                out.append(f.read().split("?>")[-1])
            out.append("<p><a href='figure.svg'>The figure</a></p>")
        except mieco.NotNativeError:
            pass  # R's mieco draws it.
    for part in result.parts or [None]:
        try:
            table = result.to_dict(part)
        except mieco.Error:
            continue
        file = f"{part or 'table'}.tsv"
        rows = list(zip(*table.values()))
        with open(os.path.join(output_dir, file), "w", encoding="utf-8", newline="") as f:
            f.write("\t".join(table) + "\n")
            f.writelines("\t".join("" if v is None or v != v else str(v) for v in row) + "\n" for row in rows)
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
