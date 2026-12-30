# =============================================================================
# Shared figure helper. Every figure script sources this and writes ONLY
# through save_fig(), which owns the output directory.
#
# Contract: call sites pass a bare name; the helper supplies the directory.
# A name containing a path separator is rejected, so a call site written under
# the other contract fails loudly instead of writing to the repo root.
# =============================================================================

suppressPackageStartupMessages({
  library(journalfig)   # attaches ggplot2 + patchwork
  library(dplyr)
  library(tidyr)
  library(readr)
  library(yaml)
})

jf_config("journal_fig.json")
jf_font("collab")        # FIRST, before any layer is built (Arial for the consortium)

CFG <- yaml::read_yaml("config.yaml")
PAL <- jf()$palette
FONT <- resolve_font(tabular = FALSE)   # Arial has no tabular digits; see theme_fig()

# The PDF is rendered from the SVG by librsvg (rsvg-convert, in envs/figures.yml),
# not by cairo_pdf. R's cairo device lays text out through pango, which rounds every
# glyph advance to a whole point at 72 dpi, so letter spacing in the cairo_pdf output
# was uneven (up to 0.45 pt per glyph at 6.5 pt). A project fontconfig with hinting and
# hint metrics off did not change it, because pango rounds glyph positions itself.
# librsvg turns that rounding off; its PDF keeps live, subset-embedded Arial text.
# PANGOCAIRO_BACKEND=fc makes it shape through fontconfig + HarfBuzz rather than macOS
# CoreText, which tightened "f" pairs beyond the font's own kerning (ff -88 units
# where Arial's GPOS gives -37), so glyphs sit at Arial's advances plus its GPOS
# kerning (scripts/figures/check_figure.py checks it).
# The SVG stays the Illustrator handoff.
save_fig <- function(plot, name, width = "2col", height_mm,
                     fmt = c("svg", "pdf", "png"), outdir = "work/figures", ...) {
  if (grepl("[/\\\\]", name))
    stop("save_fig(): pass a bare name, the helper owns the directory. Got: ",
         name, call. = FALSE)
  fmt <- match.arg(fmt, several.ok = TRUE)
  out <- save_journal(plot, name, width = width, height_mm = height_mm,
                      fmt = union(setdiff(fmt, "pdf"), if ("pdf" %in% fmt) "svg"),
                      outdir = outdir, ...)
  if ("pdf" %in% fmt) {
    svg <- file.path(outdir, paste0(name, ".svg")); pdf <- file.path(outdir, paste0(name, ".pdf"))
    rsvg <- Sys.which("rsvg-convert")
    if (!nzchar(rsvg)) stop("save_fig(): rsvg-convert not found; run in the r env (envs/figures.yml)", call. = FALSE)
    # SOURCE_DATE_EPOCH fixes the PDF creation date, so a rebuild is byte-identical.
    # pango's fc font map prints one known notice ("Fontconfig warning: using without
    # calling FcInit()") on some runs; it is dropped, and any other output stops the build
    unlink(pdf)
    msg <- suppressWarnings(system2(rsvg, c("-f", "pdf", "-o", shQuote(pdf), shQuote(svg)),
                                    env = c("PANGOCAIRO_BACKEND=fc", "SOURCE_DATE_EPOCH=0"), stdout = TRUE, stderr = TRUE))
    msg <- msg[msg != "Fontconfig warning: using without calling FcInit()"]
    if (length(msg) || !is.null(attr(msg, "status")) || !file.exists(pdf))
      stop("save_fig(): rsvg-convert failed for ", svg, ": ", paste(msg, collapse = " | "), call. = FALSE)
    check_pdf_fonts(pdf)
    if (!"svg" %in% fmt) { unlink(svg); out <- setdiff(out, svg) }
    out <- c(out, pdf)
  }
  invisible(out)
}

# lines in mm from a spec in points
lw <- function(pt) pt_to_mm(pt)
tx <- function(pt) pt_to_size(pt)

# Arial ships no tabular digits and journalfig's registered tnum variant is not
# visible to cairo_pdf, so every axis uses the plain family. Our y axes here are
# pathway names and NES on a short range, so proportional digits cost nothing.
theme_fig <- function(width = "2col", ticks = "none") {
  fam <- resolve_font(tabular = FALSE)
  suppressWarnings(theme_journal(width, ticks = ticks)) +
    theme(axis.text.y = element_text(family = fam, colour = "black",
                                     size = jf()$type_pt$axis_text))
}
