#!/usr/bin/env python3
"""Shrink an SVG exported from IGV by removing shapes that draw nothing new.

IGV writes SVGs  full of shapes that are invisible or drawn many times over 
in the same place (gene features from overlapping transcripts collapse onto 
the same pixels). This script removes, in order:

  1. <line> elements with no stroke (after inheritance) and no markers.
     A line has no interior, so without a stroke it paints nothing.
  2. <line> elements of zero length (x1,y1 == x2,y2) with no markers.
     Inkscape does not draw these at all. Viewers that follow SVG 2 draw a
     tiny square cap (stroke-width wide) instead, so in those viewers this
     step can leave sub-pixel specks or slivers where the cap was not
     already covered by another shape.
  3. Duplicate shapes: same element type, geometry, final position and
     effective style (fill, stroke, clipping, opacity, ...). Opaque shapes
     drawn repeatedly have darker anti-aliased edges, so edge pixels can
     render slightly lighter afterwards.
  4. Groups left empty by the steps above (repeated until none remain).

The output is a reformatted (indented) copy; the input file is not modified.
Uses only the Python standard library.

Usage:
    python igv_svg_cleanup.py IN.svg [-o OUT.svg] [--skip-unstroked]
                                     [--skip-zero-length] [--skip-duplicates]
"""

import argparse
import collections
import math
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

SVG_NS = "http://www.w3.org/2000/svg"
SVG = "{%s}" % SVG_NS
NAMESPACES = {
    "": SVG_NS,
    "xlink": "http://www.w3.org/1999/xlink",
    "inkscape": "http://www.inkscape.org/namespaces/inkscape",
    "sodipodi": "http://sodipodi.sourceforge.net/DTD/sodipodi-0.dtd",
}

SHAPES = {SVG + t for t in ("rect", "line", "path", "polygon", "polyline", "circle", "ellipse")}
# Containers whose contents are not painted directly; never touched.
NON_RENDERED = {SVG + t for t in ("defs", "clipPath", "mask", "marker", "pattern", "symbol")}
# Presentation properties that do NOT inherit: they apply per element and are
# recorded along the ancestor chain rather than resolved to a single value.
NON_INHERITED = {"clip-path", "mask", "filter", "opacity", "display"}
MARKERS = ("marker", "marker-start", "marker-mid", "marker-end")
# Attributes that are identifiers or metadata, not appearance.
IGNORED = {"id", "class", "transform", "style"}
IDENTITY = (1.0, 0.0, 0.0, 1.0, 0.0, 0.0)


def local(tag):
    return tag.split("}")[-1] if isinstance(tag, str) else ""


def own_props(el):
    """Presentation attributes set on this element; style="" overrides attributes."""
    props = {local(k): v for k, v in el.attrib.items()
             if local(k) not in IGNORED and "}" not in k}
    for decl in (el.get("style") or "").split(";"):
        if ":" in decl:
            k, v = decl.split(":", 1)
            props[k.strip()] = v.strip()
    return props


def parse_transform(text):
    """Return the affine matrix (a, b, c, d, e, f) of an SVG transform list."""
    m = IDENTITY
    for name, args in re.findall(r"(\w+)\s*\(([^)]*)\)", text or ""):
        v = [float(x) for x in re.split(r"[\s,]+", args.strip()) if x]
        if name == "matrix":
            t = tuple(v)
        elif name == "translate":
            t = (1, 0, 0, 1, v[0], v[1] if len(v) > 1 else 0)
        elif name == "scale":
            t = (v[0], 0, 0, v[1] if len(v) > 1 else v[0], 0, 0)
        elif name == "rotate":
            a = math.radians(v[0])
            cx, cy = (v[1], v[2]) if len(v) == 3 else (0, 0)
            cos, sin = math.cos(a), math.sin(a)
            t = (cos, sin, -sin, cos, cx - cos * cx + sin * cy, cy - sin * cx - cos * cy)
        elif name == "skewX":
            t = (1, 0, math.tan(math.radians(v[0])), 1, 0, 0)
        elif name == "skewY":
            t = (1, math.tan(math.radians(v[0])), 0, 1, 0, 0)
        else:
            raise ValueError(f"unknown transform {name!r}")
        m = multiply(m, t)
    return m


def multiply(m, n):
    a, b, c, d, e, f = m
    A, B, C, D, E, F = n
    return (a * A + c * B, b * A + d * B, a * C + c * D, b * C + d * D,
            a * E + c * F + e, b * E + d * F + f)


class Svg:
    def __init__(self, path):
        builder = ET.TreeBuilder(insert_comments=True)
        self.tree = ET.parse(path, ET.XMLParser(target=builder))
        self.root = self.tree.getroot()
        self.refresh()
        text = Path(path).read_text(encoding="utf-8", errors="replace")
        self.referenced = set(re.findall(r"url\(\s*#([^)\s]+)\s*\)", text)) | \
            set(re.findall(r"href\s*=\s*[\"']#([^\"']+)[\"']", text))

    def refresh(self):
        self.parent = {c: p for p in self.root.iter() for c in p}

    def chain(self, el):
        """Element and its ancestors, nearest first."""
        out = []
        while el is not None:
            out.append(el)
            el = self.parent.get(el)
        return out

    def removable(self, el):
        if el.get("id") in self.referenced:
            return False
        return not any(a.tag in NON_RENDERED for a in self.chain(el)[1:])

    def computed(self, el, name, default):
        for a in self.chain(el):
            v = own_props(a).get(name)
            if v is not None and v != "inherit":
                return v
        return default

    def render_key(self, el):
        """Everything that determines how this shape is painted."""
        inherited = {}
        per_level = []  # non-inherited properties, with the CTM where they apply
        ctm = IDENTITY
        for a in reversed(self.chain(el)):  # root first
            ctm = multiply(ctm, parse_transform(a.get("transform")))
            props = own_props(a)
            for k, v in props.items():
                if k in NON_INHERITED:
                    if a is not el:
                        per_level.append((k, v, tuple(round(x, 6) for x in ctm)))
                elif v != "inherit":
                    inherited[k] = v
        own = own_props(el)
        own_non_inh = tuple(sorted((k, v) for k, v in own.items() if k in NON_INHERITED))
        return (el.tag, tuple(round(x, 6) for x in ctm),
                tuple(sorted(inherited.items())), own_non_inh, tuple(per_level))

    def remove(self, els):
        for el in els:
            self.parent[el].remove(el)
        self.refresh()

    def remove_empty_groups(self):
        total = 0
        while True:
            empty = [g for g in self.root.iter(SVG + "g")
                     if len(g) == 0 and not (g.text or "").strip()
                     and g in self.parent and self.removable(g)]
            if not empty:
                return total
            self.remove(empty)
            total += len(empty)


def has_marker(svg, el):
    return any(svg.computed(el, m, "none") != "none" for m in MARKERS)


def unstroked_lines(svg):
    return [el for el in svg.root.iter(SVG + "line")
            if svg.removable(el)
            and svg.computed(el, "stroke", "none") == "none"
            and not has_marker(svg, el)]


def zero_length_lines(svg):
    def coord(el, a):
        return float(el.get(a, "0"))
    return [el for el in svg.root.iter(SVG + "line")
            if svg.removable(el)
            and coord(el, "x1") == coord(el, "x2") and coord(el, "y1") == coord(el, "y2")
            and not has_marker(svg, el)]


def duplicate_shapes(svg):
    shapes = [el for el in svg.root.iter() if el.tag in SHAPES and svg.removable(el)]
    keys = [svg.render_key(el) for el in shapes]
    last = {k: i for i, k in enumerate(keys)}  # document order == paint order
    return [el for i, (el, k) in enumerate(zip(shapes, keys)) if last[k] != i]


def describe(els):
    c = collections.Counter(local(e.tag) for e in els)
    return ", ".join(f"{n} {t}" for t, n in c.most_common()) or "none"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("input", type=Path, help="SVG exported from IGV")
    ap.add_argument("-o", "--output", type=Path,
                    help="output path (default: INPUT-preprocessed.svg next to the input)")
    ap.add_argument("--skip-unstroked", action="store_true", help="keep lines with no stroke")
    ap.add_argument("--skip-zero-length", action="store_true", help="keep zero-length lines")
    ap.add_argument("--skip-duplicates", action="store_true", help="keep duplicate shapes")
    args = ap.parse_args(argv)

    out = args.output or args.input.with_name(args.input.stem + "-preprocessed.svg")
    if out.resolve() == args.input.resolve():
        ap.error("output would overwrite the input; choose a different -o path")

    for prefix, uri in NAMESPACES.items():
        ET.register_namespace(prefix, uri)
    svg = Svg(args.input)
    before = collections.Counter(local(e.tag) for e in svg.root.iter() if local(e.tag))

    steps = [
        ("lines with no stroke", unstroked_lines, args.skip_unstroked),
        ("zero-length lines", zero_length_lines, args.skip_zero_length),
        ("duplicate shapes", duplicate_shapes, args.skip_duplicates),
    ]
    for label, find, skip in steps:
        if skip:
            print(f"skipped: {label}")
            continue
        found = find(svg)
        svg.remove(found)
        print(f"removed {label}: {describe(found)}")
    print(f"removed empty groups: {svg.remove_empty_groups()}")

    after = collections.Counter(local(e.tag) for e in svg.root.iter() if local(e.tag))
    print("elements before -> after: " + ", ".join(
        f"{t} {before[t]}->{after[t]}" for t, _ in before.most_common(6)))

    ET.indent(svg.tree, space=" ")
    svg.tree.write(out, encoding="UTF-8", xml_declaration=True)
    print(f"wrote {out} ({args.input.stat().st_size / 1e6:.2f} MB -> {out.stat().st_size / 1e6:.2f} MB)")


if __name__ == "__main__":
    sys.exit(main())
