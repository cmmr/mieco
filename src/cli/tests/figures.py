# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
"""Figures of the command-line program as PDF and PNG, held to the SVG of the
same command (run_cases.py). Python's standard library alone reads all three
here; poppler and pngcheck too, where they are installed.

- PDF: the same shapes and lines in the same order, colours and widths, each number
  within 0.011 points (both files are written to a hundredth); text with the same letters,
  size and place, to 0.02 points by the widths that the file gives.
- PNG: ticks and points that stand by themselves have their centre within 0.12
  pixels of where the SVG has it, and points their colour.
"""

import math
import re
import shutil
import struct
import subprocess
import xml.etree.ElementTree as ET
import zlib

NUMBERS = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
SVG = "{http://www.w3.org/2000/svg}"


class Wrong(Exception):
    pass


def need(ok, *what):
    if not ok:
        raise Wrong(" ".join(str(w) for w in what)[:600])


def rgb(color):
    return None if color in (None, "none") else tuple(int(color[k : k + 2], 16) for k in (1, 3, 5))


# ------------------------------------------------------------------------------
# SVG: ("shape", subpaths, fill, stroke, width, is a cell), ("text", ...), ("image", x, y, w, h).
# A subpath is ("O", x, y, r) or ("L" or "Z", points).
# ------------------------------------------------------------------------------
def path_of(d):
    out = []
    for part in re.findall(r"M[^M]*", d):
        v = [float(x) for x in NUMBERS.findall(part)]
        if "A" in part:  # x - r, y, r, r, 0 1 0, x + r, y ...
            out.append(("O", (v[0] + v[7]) / 2, v[1], (v[7] - v[0]) / 2))
        else:
            out.append(("Z" if "Z" in part else "L", v))
    return out


def read_svg(data):
    root = ET.fromstring(data)
    items = []
    for e in root.iter():
        tag = e.tag.replace(SVG, "")
        if tag == "rect" and (e.get("width") == "100%" or e.get("fill") is None):
            continue  # (The page's, and a clip's.)
        n = lambda k: float(e.get(k, 0))
        if tag in ("path", "rect"):
            subs = path_of(e.get("d")) if tag == "path" else [("R", [n("x"), n("y"), n("width"), n("height")])]
            fill, stroke = rgb(e.get("fill")), rgb(e.get("stroke"))
            if fill or stroke:
                opaque = "fill-opacity" not in e.keys()
                items.append(("shape", subs, fill, stroke, n("stroke-width") if stroke else 0, e.get("shape-rendering") == "crispEdges", opaque, e.get("stroke-dasharray")))
        elif tag == "image":
            items.append(("image", n("x"), n("y"), n("width"), n("height")))
        elif tag == "text":
            h = {None: 0, "middle": 0.5, "end": 1}[e.get("text-anchor")]
            at = [float(x) for x in NUMBERS.findall(e.get("transform", ""))] or [0, 0, 0]
            lines = [t for t in e if t.get("x") is not None]
            for t in lines or [e]:
                text = "".join(t.itertext())
                if text:
                    items.append(("text", text, float(t.get("x")), float(t.get("y")), n("font-size"), h, at, rgb(e.get("fill")), e.get("font-weight") == "bold", e.get("stroke") is not None))
    return [float(x) for x in root.get("viewBox").split()][2:], items


# ------------------------------------------------------------------------------
# PDF.
# ------------------------------------------------------------------------------
def read_pdf(data):
    need(data.startswith(b"%PDF-1.4\n") and data.endswith(b"%%EOF\n"), "not a PDF")
    xref = int(re.search(rb"startxref\n(\d+)\n%%EOF\n$", data).group(1))
    need(data[xref : xref + 5] == b"xref\n", "startxref")
    rows = data[xref:].split(b"\n")
    count = int(rows[1].split()[1])
    objects = {}
    for k in range(1, count):
        at = int(rows[2 + k].split()[0])
        head = b"%d 0 obj\n" % k
        need(data[at : at + len(head)] == head, "object", k)
        body = data[at + len(head) :]
        m = re.match(rb"(<<.*?>>)\nstream\n", body, re.S)
        if m and b"endobj" not in m.group(1):
            n = int(re.search(rb"/Length (\d+)>>", m.group(1)).group(1))
            need(body[m.end() + n :].startswith(b"\nendstream\nendobj\n"), "the length of object", k)
            objects[k] = (m.group(1).decode("latin-1"), zlib.decompress(body[m.end() : m.end() + n]))
        else:
            objects[k] = (body[: body.index(b"\nendobj\n")].decode("latin-1"), None)
    find = lambda what: next(v for v in objects.values() if what in v[0])
    page = find("/Type /Page ")[0]
    size = [float(x) for x in re.search(r"/MediaBox \[0 0 (\S+) (\S+) *\]", page).groups()]
    fonts = {}
    for name, k in re.findall(r"/(F\d) (\d+) 0 R", page):
        font = objects[int(k)][0]
        letters = objects[int(re.search(r"/ToUnicode (\d+)", font).group(1))][1].decode()
        kid = objects[int(re.search(r"\[(\d+) 0 R\]", font).group(1))][0]
        about = objects[int(re.search(r"/FontDescriptor (\d+)", kid).group(1))][0]
        file = objects[int(re.search(r"/FontFile2 (\d+)", about).group(1))][1]
        check_font(file)
        fonts[name] = (
            {int(g, 16): bytes.fromhex(u).decode("utf-16-be") for g, u in re.findall(r"<(\w{4})> <(\w+)>", letters)},
            {int(g): float(w) for g, w in re.findall(r"(\d+) \[(\S+) \]", kid)},
        )
    content = objects[int(re.search(r"/Contents (\d+)", page).group(1))][1].decode("latin-1")
    return size, content, fonts


def check_font(b):
    """A TrueType file whose sums and places are right."""
    n = struct.unpack(">H", b[4:6])[0]
    t = {}
    word = lambda s: sum(struct.unpack(">%dI" % (len(s) // 4), s)) & 0xFFFFFFFF
    for k in range(n):
        tag, total, at, size = struct.unpack(">4sIII", b[12 + 16 * k : 28 + 16 * k])
        t[tag] = b[at : at + size]
        body = t[tag] + b"\0" * (-size % 4)
        if tag == b"head":
            body = body[:8] + b"\0\0\0\0" + body[12:]
        need(len(t[tag]) == size and word(body) == total, "the font's table", tag)
    need(set(t) == {b"glyf", b"head", b"hhea", b"hmtx", b"loca", b"maxp"} and word(b) == 0xB1B0AFBA, "the font's sum")
    glyphs = struct.unpack(">H", t[b"maxp"][4:6])[0]
    loca = struct.unpack(">%dI" % (glyphs + 1), t[b"loca"])
    need(list(loca) == sorted(loca) and loca[-1] == len(t[b"glyf"]), "the font's glyphs")


def items_of(content, fonts):
    """What the page draws, as read_svg() has it. (Text in the pieces that it is written in.)"""
    items, stack, subs, now = [], [], [], None
    state = {"fill": (0, 0, 0), "stroke": (0, 0, 0), "width": 1, "font": None, "tr": 0, "clear": 255}
    kept, matrix, actual = [], None, None
    for t in re.findall(r"<<|>>|<[0-9A-Fa-f]*>|\[|\]|/\w+|[^\s<>\[\]/]+", content):
        if t[0] in "<>/[]" or NUMBERS.fullmatch(t):
            stack.append(t)
            continue
        v = [float(x) for x in stack if NUMBERS.fullmatch(x)]
        if t in ("rg", "RG"):
            state["fill" if t == "rg" else "stroke"] = tuple(int(x * 255 + 0.5) for x in v)
        elif t == "gs":
            if stack[-1][1] == "A":
                state["clear"] = int(stack[-1][2:])
        elif t == "w":
            state["width"] = v[0]
        elif t == "q":
            kept.append(dict(state))
        elif t == "Q":
            state = kept.pop()
        elif t == "m":
            now = ["L", v]
            subs.append(now)
        elif t == "l":
            now[1] += v
        elif t == "c":
            now[0] = "C"
            now[1] += v[4:]
        elif t == "h":
            if now[0] == "L":
                now[0] = "Z"
        elif t == "re":
            subs.append(["R", v])
        elif t == "n":
            subs = []
        elif t in ("f", "S", "B"):
            out = [("O", (s[1][0] + s[1][4]) / 2, s[1][1], (s[1][4] - s[1][0]) / 2) if s[0] == "C" else tuple(s) for s in subs]
            fill, stroke = state["fill"] if t != "S" else None, state["stroke"] if t != "f" else None
            # (One that is seen through is filled first, then its line drawn.)
            if t == "S" and items and items[-1][0] == "shape" and items[-1][1] == out and items[-1][2] and not items[-1][3]:
                fill = items.pop()[2]
            items.append(("shape", out, fill, stroke, state["width"] if stroke else 0))
            subs = []
        elif t == "cm":
            matrix = v
        elif t == "Do":
            items.append(("image", matrix[4], matrix[5] + matrix[3], matrix[0], -matrix[3]))
        elif t == "Tf":
            state["font"] = (stack[-2][1:], v[0])
        elif t == "Tr":
            state["tr"] = v[0]
        elif t == "Tm":
            matrix = v
        elif t == "BDC":
            actual = next(bytes.fromhex(x[5:-1]).decode("utf-16-be") for x in stack if x.startswith("<FEFF"))
        elif t == "EMC":
            actual = None
        elif t == "Tj":
            name, size = state["font"]
            glyphs = [int(stack[-1][k : k + 4], 16) for k in range(1, len(stack[-1]) - 1, 4)]
            letters, widths = fonts[name]
            text = actual or "".join(letters[g] for g in glyphs)
            items.append(("text", text, matrix, size, sum(widths[g] for g in glyphs) / 1000 * size * math.hypot(matrix[0], matrix[1]), state["fill"], name == "F1", state["tr"] == 2))
        else:
            need(t in ("d", "J", "j", "W", "BT", "ET"), "the operator", t)
        stack = []
    need(not kept and not subs, "what is left open")
    return items


def same_shape(a, b):
    """The largest difference of the numbers of two shapes, the SVG's `a` and the PDF's."""
    need(a[2:4] == b[2:4], "colours", a[2:4], b[2:4])
    need(len(a[1]) == len(b[1]), "parts", a[1], b[1])
    far = abs(a[4] - b[4])
    for p, q in zip(a[1], b[1]):
        need(p[0] == q[0], "kinds of parts", p, q)
        x, y = (p[1:], q[1:]) if p[0] == "O" else (p[1], q[1])
        need(len(x) == len(y), "numbers", p, q)
        d = [abs(i - j) for i, j in zip(x, y)]
        if a[5]:  # (A cell reaches 0.3 points under the next ones.)
            d = [d[0], abs(x[1] + x[3] - y[1] - y[3]), min(d[2], abs(d[2] - 0.3)), min(d[3], abs(d[3] - 0.3))]
        far = max([far] + d)
    return far


def check_pdf(svg, pdf):
    (size, want), (page, content, fonts) = read_svg(svg), read_pdf(pdf)
    need(size == page, "size", size, page)
    got = items_of(content, fonts)
    if got and got[0][0] == "shape" and got[0][1] == [("R", [0.0, 0.0] + page)]:
        got = got[1:]  # (The page's colour.)
    k, far = 0, [0, 0]
    for a in want:
        need(k < len(got), "nothing for", a)
        b = got[k]
        need(a[0] == b[0], a, "is", b)
        if a[0] == "shape":
            far[0] = max(far[0], same_shape(a, b))
        elif a[0] == "image":
            far[0] = max([far[0]] + [abs(x - y) for x, y in zip(a[1:], b[1:])])
        else:
            # All pieces of the line; its beginning is as far from the SVG's place as it is wide.
            text, wide, first = "", 0, b
            whole = a[1]
            while len(text) < len(whole.replace("\u0301", "")):
                need(k < len(got) and got[k][0] == "text", "text", a[1], text)
                b = got[k]
                need(b[5] == a[7] and b[6] == a[8] and b[7] == a[9], "how text is written", a, b)
                need(min(abs(b[3] - a[4]), abs(b[3] - 0.7 * a[4])) < 0.0101, "size of text", a, b)
                text += b[1]
                wide += b[4]
                k += 1
            k -= 1
            need(text == whole.replace("\u0301", ""), "text", repr(a[1]), repr(text))
            turn = math.radians(-a[6][2])
            m = first[2]
            x, y = a[2] - a[5] * wide, a[3]
            x, y = a[6][0] + x * math.cos(turn) + y * math.sin(turn), a[6][1] - x * math.sin(turn) + y * math.cos(turn)
            far[1] = max(far[1], abs(m[4] - x), abs(m[5] - y))
            need(abs((math.degrees(math.atan2(-m[1], m[0])) + a[6][2] + 180) % 360 - 180) < 0.02, "angle", a, m)
        k += 1
    need(k == len(got), "more in the PDF:", got[k : k + 1])
    return far


# ------------------------------------------------------------------------------
# PNG.
# ------------------------------------------------------------------------------
def read_png(data):
    """Width, height, pixels to the inch, and rows of bytes, three to a pixel."""
    need(data[:8] == b"\x89PNG\r\n\x1a\n", "not a PNG")
    at, parts, names = 8, {}, []
    while at < len(data):
        n = struct.unpack(">I", data[at : at + 4])[0]
        kind, body = data[at + 4 : at + 8], data[at + 8 : at + 8 + n]
        need(struct.unpack(">I", data[at + 8 + n : at + 12 + n])[0] == zlib.crc32(kind + body), "the sum of", kind)
        parts[kind] = parts.get(kind, b"") + body
        names.append(kind)
        at += 12 + n
    need(names[0] == b"IHDR" and names[-1] == b"IEND" and at == len(data), "the parts", names)
    w, h, bits, color = struct.unpack(">IIBB", parts[b"IHDR"][:10])
    need(bits == 8 and color in (2, 3), "bits", bits, color)
    wide = w * (3 if color == 2 else 1)
    step = 3 if color == 2 else 1
    raw = zlib.decompress(parts[b"IDAT"])
    need(len(raw) == h * (wide + 1), "the data's length")
    rows, last = [], bytearray(wide)
    for r in range(h):
        how, row = raw[r * (wide + 1)], bytearray(raw[r * (wide + 1) + 1 : (r + 1) * (wide + 1)])
        if how == 2:
            row = bytearray((a + b) & 255 for a, b in zip(row, last))
        elif how:
            for i in range(wide):
                a, b, c = row[i - step] if i >= step else 0, last[i], last[i - step] if i >= step else 0
                if how == 1:
                    p = a
                elif how == 3:
                    p = (a + b) // 2
                else:
                    q = a + b - c
                    p = min((abs(q - a), 0, a), (abs(q - b), 1, b), (abs(q - c), 2, c))[2]
                row[i] = (row[i] + p) & 255
        last = row
        if color == 3:
            pal = parts[b"PLTE"]
            row = bytearray(b"".join(pal[3 * v : 3 * v + 3] for v in row))
        rows.append(row)
    dpi = struct.unpack(">I", parts[b"pHYs"][:4])[0] * 0.0254 if b"pHYs" in parts else 0
    return w, h, dpi, rows


def check_png(svg, png, dpi):
    size, items = read_svg(svg)
    w, h, says, rows = read_png(png)
    z = dpi / 72
    need((w, h) == tuple(max(1, math.floor(s * z + 0.500001)) for s in size) and abs(says - dpi) < 0.05, "size", w, h, says)

    # Where each mark is, in pixels: those that no other touches are measured.
    boxes = []
    for a in items:
        if a[0] == "text":
            r = 2 * a[4] + 0.7 * a[4] * len(a[1])
            x, y = (a[6][0], a[6][1]) if a[6][2] else (a[2], a[3])
            boxes.append((x - r, y - r, x + r, y + r) if a[6][2] else (x - (a[5] * 0.7 * len(a[1]) + 1) * a[4], y - 1.5 * a[4], x + ((1 - a[5]) * 0.7 * len(a[1]) + 1) * a[4], y + a[4]))
        elif a[0] == "image":
            boxes.append((a[1], a[2], a[1] + a[3], a[2] + a[4]))
        else:
            for s in a[1]:
                e = a[4] / 2
                if s[0] == "O":
                    boxes.append((s[1] - s[3] - e, s[2] - s[3] - e, s[1] + s[3] + e, s[2] + s[3] + e))
                elif s[0] == "R":
                    x, y, u, v = s[1]
                    if a[2]:
                        boxes.append((x - e, y - e, x + u + e, y + v + e))
                    else:
                        boxes += [(x - e, y - e, x + u + e, y + e), (x - e, y + v - e, x + u + e, y + v + e), (x - e, y - e, x + e, y + v + e), (x + u - e, y - e, x + u + e, y + v + e)]
                else:
                    xs, ys = s[1][::2], s[1][1::2]
                    boxes.append((min(xs) - e, min(ys) - e, max(xs) + e, max(ys) + e))
    # (With a pixel more on each side, as those at the edges of a box are counted whole.)
    alone = lambda b, but: not any(o is not but and o[0] < b[2] + 1 / z and o[2] > b[0] - 1 / z and o[1] < b[3] + 1 / z and o[3] > b[1] - 1 / z for o in boxes)

    def center(x0, y0, x1, y1):
        """The middle of the ink in a box of points, and how much there is."""
        sx = sy = total = 0
        for r in range(max(0, math.floor(y0 * z)), min(h, math.ceil(y1 * z))):
            for c in range(max(0, math.floor(x0 * z)), min(w, math.ceil(x1 * z))):
                v = 765 - sum(rows[r][3 * c : 3 * c + 3])
                sx += v * (c + 0.5)
                sy += v * (r + 0.5)
                total += v
        return (sx / total, sy / total, total) if total else (math.nan, math.nan, 0)

    far, measured, k = 0, 0, 0
    for a in items:
        if a[0] != "shape":
            k += 1
            continue
        for s in a[1]:
            own = boxes[k]
            k += 1 if s[0] != "R" or a[2] else 4
            if measured > 60:
                continue
            gap = 2.5 / z
            if s[0] == "O" and a[2] and a[6] and a[2] == a[3] or s[0] == "O" and a[2] and a[6] and not a[3]:
                b = (own[0] - gap, own[1] - gap, own[2] + gap, own[3] + gap)
                if s[3] * z > 2 and b[0] > 0 and b[1] > 0 and b[2] < size[0] and b[3] < size[1] and alone(b, own) and sum(a[2]) < 600:
                    x, y, _ = center(*b)
                    far = max(far, abs(x - s[1] * z), abs(y - s[2] * z))
                    r, c = int(s[2] * z), int(s[1] * z)
                    need(tuple(rows[r][3 * c : 3 * c + 3]) == a[2], "the colour of a point at", s, tuple(rows[r][3 * c : 3 * c + 3]), a[2])
                    measured += 1
            elif s[0] == "L" and len(s[1]) == 4 and a[3] and not a[7] and sum(a[3]) < 600:
                # (Across a tick, near its middle.)
                x0, y0, x1, y1 = s[1]
                up = x0 == x1
                if not (up or y0 == y1) or max(abs(x1 - x0), abs(y1 - y0)) * z < 8 or max(abs(x1 - x0), abs(y1 - y0)) > 20:
                    continue
                x, y, e = (x0 + x1) / 2, (y0 + y1) / 2, a[4] / 2 + gap
                one = 1 / z
                x, y = (x, (math.floor(y * z) + 0.5) / z) if up else ((math.floor(x * z) + 0.5) / z, y)
                b = (x - e, y - one / 4, x + e, y + one / 4) if up else (x - one / 4, y - e, x + one / 4, y + e)
                if alone(b, own) and b[0] > 0 and b[1] > 0 and b[2] < size[0] and b[3] < size[1]:
                    cx, cy, _ = center(*b)
                    # (A line thinner than a pixel that lies within one has its ink in that
                    # one's middle: up to half of what it leaves, less 0.03 of the 0.12.)
                    far = max(far, (abs(cx - x * z) if up else abs(cy - y * z)) - (0.03 if a[4] * z < 1 else 0))
                    measured += 1
    need(far < 0.12, "a mark is", far, "pixels away")
    return far, measured


# ------------------------------------------------------------------------------
# Other programs.
# ------------------------------------------------------------------------------
def check_others(folder, pdf, png, dpi):
    """What poppler draws of the PDF is the PNG, but for few pixels; its letters; and pngcheck."""
    if shutil.which("pngcheck"):
        p = subprocess.run(["pngcheck", "-q", png], cwd=folder, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        need(p.returncode == 0, "pngcheck:", p.stdout)
    if shutil.which("qpdf"):
        p = subprocess.run(["qpdf", "--check", pdf], cwd=folder, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        need(p.returncode == 0, "qpdf:", p.stdout)
    if not shutil.which("pdftocairo"):
        return 0
    p = subprocess.run(["pdftocairo", "-png", "-singlefile", "-r", str(dpi), pdf, "drawn"], cwd=folder, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    need(p.returncode == 0 and not p.stderr, "pdftocairo:", p.stderr)
    with open(folder + "/drawn.png", "rb") as f, open(folder + "/" + png, "rb") as g:
        a, b = read_png(f.read()), read_png(g.read())
    need(a[:2] == b[:2], "sizes", a[:2], b[:2])
    off = 0
    for p, q in zip(a[3], b[3]):
        if p != q:
            off += sum(max(abs(p[i + j] - q[i + j]) for j in range(3)) > 128 for i in range(0, len(p), 3) if p[i : i + 3] != q[i : i + 3])
    need(off <= 0.005 * a[0] * a[1], off, "of", a[0] * a[1], "pixels differ from what poppler draws")
    return off / (a[0] * a[1])
