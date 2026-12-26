#!/usr/bin/env python3
"""Draw the Bird's Beak TCAD logo and write every copy the project uses (SVG, text as outlines).

    python3 packaging/logo/make_logo.py

The mark is a LOCOS cross-section: silicon, the field oxide that tapers into the bird's beak, and the nitride
mask it lifts. Needs numpy, scipy, fontTools, the Lato fonts and, for the manual's favicon, ImageMagick.
"""
from pathlib import Path
import subprocess

import numpy as np
from fontTools.pens.svgPathPen import SVGPathPen
from fontTools.pens.transformPen import TransformPen
from fontTools.ttLib import TTFont
from scipy.special import erfc

ROOT = Path(__file__).resolve().parents[2]
LOGO = ROOT / "packaging/logo"
LATO = "/usr/share/fonts/truetype/lato/Lato-%s.ttf"
AIR, AIR_ON_DARK, SILICON, OXIDE, NITRIDE = "#121826", "#26314a", "#8d97a8", "#3b82e6", "#3fbf7f"
INK, MUTED = "#1c2230", "#5a6478"

# The mark in a 128 x 128 box. The oxide edge is an erfc; 44 % of the oxide lies below the old silicon surface.
SURFACE, THICKNESS, EDGE, SLOPE, PAD_OXIDE = 66.0, 58.0, 55.0, 27.0, 2.6
x = np.linspace(0, 128, 97)
part = 0.5 * erfc((x - EDGE) / SLOPE)
top, bottom = SURFACE - 0.56 * THICKNESS * part, SURFACE + 0.44 * THICKNESS * part


def line(xs, ys):
    return "L".join(f"{a:.2f} {b:.2f}" for a, b in zip(xs, ys))


def area(xs, upper, lower_xs, lower):
    return f"M{line(xs, upper)}L{line(lower_xs[::-1], lower[::-1])}Z"


def mark(name, *, air=AIR, silicon=SILICON, oxide=OXIDE, nitride=NITRIDE):
    """The mark; name: a clip id of its own, for pages with several. nitride=None: for 32 px and less."""
    surface = top - (PAD_OXIDE if nitride else 0)
    shapes = [f'<rect width="128" height="128" fill="{air}"/>'] if air else []
    shapes += [f'<path d="M{line(x, bottom)}L128 128L0 128Z" fill="{silicon}"/>',
               f'<path d="{area(x, surface, x, bottom)}" fill="{oxide}"/>']
    if nitride:                                  # even thickness, square end, on the oxide (0.3 overlap: no seam)
        xs, ys = x[x >= 50], surface[x >= 50]
        dx, dy = np.gradient(xs), np.gradient(ys)
        nx, ny = dy / np.hypot(dx, dy), -dx / np.hypot(dx, dy)
        low, high = [(np.append(xs + d * nx, 132), np.append(ys + d * ny, ys[-1] - d)) for d in (-0.3, 8.5)]
        shapes.append(f'<path d="{area(*low, *high)}" fill="{nitride}"/>')
    return (f'<clipPath id="{name}"><rect width="128" height="128" rx="28"/></clipPath>'
            f'<g clip-path="url(#{name})">{"".join(shapes)}</g>')


def outlines(text, weight, size, left, baseline, color, spacing):
    font = TTFont(LATO % weight)
    glyphs, names, scale = font.getGlyphSet(), font.getBestCmap(), size / font["head"].unitsPerEm
    path = ""
    for letter in text:
        pen = SVGPathPen(glyphs, lambda v: f"{v:.2f}")
        glyph = glyphs[names[ord(letter)]]
        glyph.draw(TransformPen(pen, (scale, 0, 0, -scale, left, baseline)))
        path += pen.getCommands()
        left += glyph.width * scale + spacing
    return f'<path d="{path}" fill="{color}"/>', left - spacing


def write(width, body, *files):
    text = (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width:.0f} 128" width="{width:.0f}" height="128" '
            f'role="img"><title>Bird\'s Beak TCAD</title>{body}</svg>\n')
    for file in files:
        (ROOT / file).write_text(text, encoding="utf-8")


def logo(symbol, name_color, tcad_color, *files):
    name, right = outlines("Bird\u2019s Beak", "Heavy", 66, 156, 74, name_color, -0.6)
    tcad, _ = outlines("TCAD", "Medium", 30, 158, 116, tcad_color, 9)
    write(right + 4, symbol + name + tcad, *files)


logo(mark("light"), INK, MUTED, "packaging/logo/birdsbeak-logo.svg", "docs/images/birdsbeak-logo.svg")
logo(mark("dark", air=AIR_ON_DARK), "#ffffff", "#aab4c8", "packaging/logo/birdsbeak-logo-dark.svg")
logo(mark("print", air=None, silicon="#8a8a8a", oxide="#000", nitride="#c4c4c4"), "#000", "#000",
     "packaging/logo/birdsbeak-logo-mono.svg")
write(128, mark("icon"), "packaging/birdsbeak.svg")
write(128, mark("small", air=AIR_ON_DARK, nitride=None), "packaging/logo/birdsbeak-icon-small.svg",
      "suprem_viewer/webapp/static/img/birdsbeak-icon-small.svg", "pages/img/birdsbeak-icon-small.svg")
subprocess.run(["magick", "-background", "none", LOGO / "birdsbeak-icon-small.svg", "-define",
                "icon:auto-resize=48,32,16", ROOT / "docs/img/favicon.ico"], check=True)
