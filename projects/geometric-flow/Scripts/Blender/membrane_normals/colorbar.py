"""A colorbar of an arrow set as an SVG, and its colors as data (plain Python, no Blender needed).

The colors are the sRGB values of the colormap ramp that the set's material uses, 0..1, evenly spaced over the
color range (Range Min to Range Max of the set).  Values outside the range are clamped to the first and last color.
"""

import json
import math


def nice_step(span, n):
    """A step of 1, 2, 2.5 or 5 times a power of ten, about span / (n - 1)."""
    raw = span / max(n - 1, 1)
    power = 10.0 ** math.floor(math.log10(raw))
    return min((m * power for m in (1.0, 2.0, 2.5, 5.0, 10.0)), key=lambda s: abs(math.log(s / raw)))


def ticks(lo, hi, n=5):
    """(values, step): multiples of a nice step inside [lo, hi] (zero is one of them when it is inside)."""
    if not hi > lo:
        return [lo], 1.0
    step = nice_step(hi - lo, n)
    first = math.ceil(lo / step - 1e-9)
    last = math.floor(hi / step + 1e-9)
    return [k * step for k in range(first, last + 1)], step


def _decimals(step):
    for d in range(0, 8):
        if abs(round(step, d) - step) < 1e-9 * step:
            return d
    return 8


def tick_label(value, step, span):
    """The text of a tick: fixed decimals for ordinary sizes, scientific for very small or large ones."""
    if abs(value) < step * 1e-9:
        return "0"
    if step < 1e-3 or span >= 1e5:
        text = f"{value:.3g}"
    else:
        text = f"{value:.{_decimals(step)}f}"
    return text.replace("-", "−")


def _hex(rgb):
    return "#%02x%02x%02x" % tuple(max(0, min(255, round(255.0 * c))) for c in rgb)


def _escape(text):
    return text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def svg(colors, lo, hi, title="", horizontal=False, n_ticks=5, stops=64):
    """The colorbar as the text of an SVG file (transparent background, sans-serif text, 14 px).

    `colors` is the list of sRGB colors (r, g, b in 0..1) of the colormap from `lo` to `hi`.
    """
    size = 14
    pad = 20
    long_side, short_side = 300, 24
    values, step = ticks(lo, hi, n_ticks)
    span = hi - lo
    labels = [tick_label(v, step, span) for v in values]
    widest = max((len(t) for t in labels), default=1) * size * 0.62
    title_width = len(title) * size * 0.6

    if horizontal:
        width = max(pad * 2 + long_side + widest / 2, pad + title_width)
        height = pad + (size + 8 if title else 0) + short_side + 8 + size + 10
        x0, y0 = pad, pad + (size + 8 if title else 0)
        w, h = long_side, short_side
    else:
        x0, y0 = pad, pad + (size + 8 if title else 0)
        w, h = short_side, long_side
        width = max(x0 + w + 10 + widest + pad, pad + title_width)
        height = y0 + h + pad

    n = len(colors)
    count = max(2, min(stops, n))
    stop_lines = []
    for i in range(count):
        t = i / (count - 1)
        stop_lines.append(f'    <stop offset="{t:.4f}" stop-color="{_hex(colors[round(t * (n - 1))])}"/>')
    direction = 'x1="0" y1="0" x2="1" y2="0"' if horizontal else 'x1="0" y1="1" x2="0" y2="0"'

    out = ['<?xml version="1.0" encoding="UTF-8"?>',
           f'<svg xmlns="http://www.w3.org/2000/svg" width="{width:.0f}" height="{height:.0f}" '
           f'viewBox="0 0 {width:.0f} {height:.0f}" font-family="Helvetica, Arial, sans-serif" font-size="{size}">',
           '  <defs>', f'  <linearGradient id="colormap" {direction}>', *stop_lines, '  </linearGradient>', '  </defs>']
    if title:
        out.append(f'  <text x="{pad}" y="{pad + size - 2}" fill="#000">{_escape(title)}</text>')
    out.append(f'  <rect x="{x0}" y="{y0}" width="{w}" height="{h}" fill="url(#colormap)" stroke="#000" stroke-width="1"/>')
    for v, label in zip(values, labels):
        f = (v - lo) / span if span > 0 else 0.5
        if horizontal:
            x = x0 + w * f
            out.append(f'  <line x1="{x:.2f}" y1="{y0 + h}" x2="{x:.2f}" y2="{y0 + h + 5}" stroke="#000" stroke-width="1"/>')
            out.append(f'  <text x="{x:.2f}" y="{y0 + h + 5 + size}" text-anchor="middle" fill="#000">{label}</text>')
        else:
            y = y0 + h * (1.0 - f)
            out.append(f'  <line x1="{x0 + w}" y1="{y:.2f}" x2="{x0 + w + 5}" y2="{y:.2f}" stroke="#000" stroke-width="1"/>')
            out.append(f'  <text x="{x0 + w + 9}" y="{y + size * 0.35:.2f}" fill="#000">{label}</text>')
    out.append("</svg>")
    return "\n".join(out) + "\n"


def data(colors, lo, hi, quantity, kind, colormap):
    """The same colorbar as a JSON-able dict: the colors, the range and what they stand for."""
    return {"quantity": quantity, "kind": kind, "colormap": colormap, "vmin": lo, "vmax": hi,
            "colorspace": "sRGB, 0 to 1, evenly spaced from vmin to vmax",
            "colors": [[round(c, 6) for c in rgb] for rgb in colors]}


def dumps(payload):
    """The JSON text, with one line per color."""
    head = {k: v for k, v in payload.items() if k != "colors"}
    rows = ",\n".join("  " + json.dumps(c) for c in payload["colors"])
    return json.dumps(head, indent=1)[:-2] + ',\n "colors": [\n' + rows + "\n ]\n}\n"
