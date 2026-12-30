"""
Helene_Doc_Print.py

Turns a Markdown report into a print-ready PDF on US Letter paper (8.5 x 11 in),
LANDSCAPE or PORTRAIT, 0.5 in margins, with every figure scaled to the page width.
Uses Qt (bundled with QGIS); no extra packages.

    md_to_letter_pdf(r"...\\Parameter_Analysis.md", landscape=True)   # -> Parameter_Analysis.pdf

Headless:  <QGIS python> Helene_Doc_Print.py <file.md> [portrait|landscape]
"""
import os
import re
import sys

from qgis.PyQt.QtCore import QMarginsF, QUrl, QSizeF
from qgis.PyQt.QtGui import QTextDocument, QPdfWriter, QPageSize, QPageLayout, QFont

DPI = 96                      # layout units: 1 in = 96 px
MARGIN_IN = 0.5

PAGE_NOTE = ("**Page setup:** US Letter, 8.5 × 11 in, **{orient}**, 0.5 in margins. "
             "The PDF beside this file is already laid out that way; when printing it, choose "
             "*{orient}* and *actual size* (not 'fit').")


def page_note(landscape=True):
    return PAGE_NOTE.format(orient="landscape" if landscape else "portrait")


def md_to_letter_pdf(md_path, pdf_path=None, landscape=True, font_pt=9.5):
    pdf_path = pdf_path or os.path.splitext(md_path)[0] + ".pdf"
    base = os.path.dirname(os.path.abspath(md_path))
    with open(md_path, encoding="utf-8") as fh:
        md = fh.read()
    page_w_in = (11.0 if landscape else 8.5) - 2 * MARGIN_IN
    img_w = int(page_w_in * DPI * 0.92)

    doc = QTextDocument()
    f = QFont("Segoe UI")
    f.setPointSizeF(font_pt)
    doc.setDefaultFont(f)
    # Qt's Markdown reader turns an image whose alt text contains `code` spans into one <img> per
    # text fragment (the same figure printed 2-3 times). The alt text is not printed anyway.
    md = re.sub(r"!\[[^\]]*\]\(", "![figure](", md)
    doc.setMarkdown(md)
    html = doc.toHtml()
    # Figures: absolute paths, scaled to the text width (Qt keeps their aspect ratio).
    def _img(m):
        src = m.group(1)
        p = src if os.path.isabs(src) or src.startswith("file:") else os.path.join(base, src)
        return f'<img src="{QUrl.fromLocalFile(os.path.normpath(p)).toString()}" width="{img_w}" />'
    html = re.sub(r'<img src="([^"]+)"[^>]*/?>', _img, html)
    # Tables: visible grid, compact cells.
    html = html.replace('<table border="1"', '<table border="1" cellspacing="0" cellpadding="3"')
    doc.setDefaultStyleSheet("table { border-collapse: collapse; } td, th { border: 1px solid #999; } "
                             "code { font-family: Consolas; }")
    doc.setHtml(html)

    w = QPdfWriter(pdf_path)
    w.setResolution(DPI)
    w.setPageSize(QPageSize(QPageSize.Letter))
    w.setPageOrientation(QPageLayout.Landscape if landscape else QPageLayout.Portrait)
    w.setPageMargins(QMarginsF(MARGIN_IN * 25.4, MARGIN_IN * 25.4, MARGIN_IN * 25.4, MARGIN_IN * 25.4),
                     QPageLayout.Millimeter)
    w.setTitle(os.path.splitext(os.path.basename(md_path))[0].replace("_", " "))
    sz = w.pageLayout().paintRectPixels(DPI).size()
    doc.setPageSize(QSizeF(sz.width(), sz.height()))
    doc.print_(w)
    del w
    return pdf_path, doc.pageCount()


if __name__ == "__main__":
    from qgis.core import QgsApplication
    if QgsApplication.instance() is None:
        _APP = QgsApplication([], True)
        _APP.initQgis()
    out, n = md_to_letter_pdf(sys.argv[1], landscape=(len(sys.argv) < 3 or sys.argv[2].lower() != "portrait"))
    print(f"{out}: {n} page(s)")
    sys.stdout.flush()
    os._exit(0)
