"""Font, clipping and warning checks for a rebuilt figure.

For figures/<name>.{pdf,svg} and the build log written by the figure rule:
  font     every named font in the PDF is Arial and no visible text uses any
           other font (cairo_pdf substitutes DejaVu silently
           when a registered alias is used), and every SVG font-family is Arial
  clipping every PDF text span lies inside the page, and no ink sits within 2 px
           of the page edge when rendered at 300 dpi (text or marks running off)
  warnings the build log has no R warning (and no "..." placeholder glyphs, which
           cairo writes for the minus sign and arrows outside a UTF-8 locale)
  spacing  every PDF text run places its glyphs at Arial's advance widths plus
           GPOS kerning, shaped by HarfBuzz from the installed Arial at the run's size,
           within SPACING_TOL_PT per glyph (cairo_pdf rounded each advance to a whole
           point; scripts/figures/fig_helpers.R save_fig now renders the PDF from the SVG)
Exit status is the number of failed checks. Prints one line per check.

Usage: python -I scripts/figures/check_figure.py <figures_dir> <log> <name>...
"""
import re
import sys
from pathlib import Path

import numpy as np
import pymupdf
import uharfbuzz as hb

EDGE_PX, DPI = 2, 300
SPACING_TOL_PT = 0.05
FONT_DIRS = [Path("/System/Library/Fonts/Supplemental"), Path("/Library/Fonts"),
             Path.home() / "Library/Fonts", Path("/usr/share/fonts")]
FONT_FILES = {(False, False): "Arial.ttf", (True, False): "Arial Bold.ttf",
              (False, True): "Arial Italic.ttf", (True, True): "Arial Bold Italic.ttf"}
_hb = {}


def hb_font(bold, italic):
    key = (bold, italic)
    if key not in _hb:
        hits = [f for d in FONT_DIRS for f in d.rglob(FONT_FILES[key])]
        if not hits:
            raise FileNotFoundError(f"no {FONT_FILES[key]} under {FONT_DIRS}")
        face = hb.Face(hb.Blob.from_file_path(str(hits[0])))
        _hb[key] = (hb.Font(face), face.upem)
    return _hb[key]


def spacing_errors(page):
    """Per text run: largest |actual - expected| glyph advance in pt. A pair whose
    error exceeds half the expected advance is not one run (for example a label drawn
    several times over itself as a halo) and is counted apart, not scored."""
    runs, skipped = [], 0
    for b in page.get_text("rawdict")["blocks"]:
        for line in b.get("lines", []):
            dx, dy = line["dir"]
            for s in line["spans"]:
                ch = s["chars"]
                if len(ch) < 2 or "Arial" not in s["font"]:
                    continue
                text = "".join(c["c"] for c in ch)
                font, upem = hb_font("Bold" in s["font"], "Italic" in s["font"])
                buf = hb.Buffer(); buf.add_str(text); buf.guess_segment_properties()
                hb.shape(font, buf, {})
                if len(buf.glyph_positions) != len(ch):
                    continue
                k = s["size"] / upem
                errs = []
                for i, pos in enumerate(buf.glyph_positions[:-1]):
                    exp = pos.x_advance * k
                    o0, o1 = ch[i]["origin"], ch[i + 1]["origin"]
                    e = (o1[0] - o0[0]) * dx + (o1[1] - o0[1]) * dy - exp
                    if abs(e) > 0.5 * exp:
                        skipped += 1
                    else:
                        errs.append(abs(e))
                if errs:
                    runs.append((max(errs), text, s["size"]))
    return sorted(runs, reverse=True), skipped


def check(name, fdir, log):
    fails = []
    pdf, svg = fdir / f"{name}.pdf", fdir / f"{name}.svg"
    doc = pymupdf.open(pdf)
    page = doc[0]
    fonts = {f[3] for f in page.get_fonts() if f[3]}
    bad = sorted(f for f in fonts if "Arial" not in f)
    fails += [f"PDF font not Arial: {', '.join(bad)}"] if bad else []
    # cairo writes unnamed Type3 fonts for space glyphs; fail only on visible text
    spans = [s for b in page.get_text("dict")["blocks"] for l in b.get("lines", []) for s in l["spans"]]
    vis = sorted({(s["font"], s["text"].strip()) for s in spans if "Arial" not in s["font"] and s["text"].strip()})
    fails += [f"visible text in non-Arial font: {vis[:5]}"] if vis else []
    fam = set(re.findall(r"font-family[:=]\s*['\"]?([^;'\"]+)", svg.read_text()))
    badsvg = sorted(f for f in fam if "Arial" not in f)
    fails += [f"SVG font-family not Arial: {', '.join(badsvg)}"] if badsvg else []

    r = page.rect
    out = []
    for b in page.get_text("dict")["blocks"]:
        for line in b.get("lines", []):
            for s in line["spans"]:
                x0, y0, x1, y1 = s["bbox"]
                if s["text"].strip() and (x0 < r.x0 - 0.1 or y0 < r.y0 - 0.1
                                          or x1 > r.x1 + 0.1 or y1 > r.y1 + 0.1):
                    out.append(s["text"].strip())
    fails += [f"text outside page: {out[:5]}"] if out else []
    pix = page.get_pixmap(dpi=DPI, alpha=False)
    a = np.frombuffer(pix.samples, np.uint8).reshape(pix.h, pix.w, pix.n)
    ink = (a < 245).any(axis=2)
    e = EDGE_PX
    edges = {"top": ink[:e].any(), "bottom": ink[-e:].any(),
             "left": ink[:, :e].any(), "right": ink[:, -e:].any()}
    hit = [k for k, v in edges.items() if v]
    fails += [f"ink at page edge: {hit}"] if hit else []
    texts = page.get_text()
    if "..." in texts or "…" in texts:
        fails.append("ellipsis glyph in PDF text (locale?)")

    runs, skipped = spacing_errors(page)
    bad = [f"{t!r} {e:.3f} pt" for e, t, _ in runs if e > SPACING_TOL_PT]
    fails += [f"glyph spacing off Arial advances in {len(bad)}/{len(runs)} runs: {bad[:5]}"] if bad else []
    spacing = f"spacing max {runs[0][0]:.3f} pt over {len(runs)} runs ({skipped} overlaid pairs skipped)" if runs else "no text runs"

    txt = log.read_text(errors="replace") if log.exists() else None
    if txt is None:
        fails.append(f"no build log at {log}")
    else:
        w = [l for l in txt.splitlines() if re.search(r"\bwarning\b|warning\(s\)|There were \d+ warnings", l, re.I)]
        fails += [f"build warnings: {w[:3]}"] if w else []
    size = f"{r.width / 72 * 25.4:.1f} x {r.height / 72 * 25.4:.1f} mm"
    print(f"{name}: {size}; fonts {sorted(fonts)}; {spacing}; " + ("PASS" if not fails else "FAIL " + " | ".join(fails)))
    return len(fails)


if __name__ == "__main__":
    fdir, log = Path(sys.argv[1]), Path(sys.argv[2])
    sys.exit(sum(check(n, fdir, log) for n in sys.argv[3:]))
