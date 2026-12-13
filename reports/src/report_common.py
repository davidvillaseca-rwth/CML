"""Shared layout helpers for the CML project reports (ReportLab)."""
import os
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import cm
from reportlab.lib import colors
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.enums import TA_JUSTIFY, TA_CENTER
from reportlab.platypus import (SimpleDocTemplate, Paragraph, Spacer, Image, Table, TableStyle,
                                KeepTogether, ListFlowable, ListItem)
from PIL import Image as PILImage

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
W = A4[0] - 4 * cm

body = ParagraphStyle("body", fontName="Times-Roman", fontSize=10.5, leading=14, alignment=TA_JUSTIFY, spaceAfter=6)
title = ParagraphStyle("title", fontName="Helvetica-Bold", fontSize=16, leading=20, alignment=TA_CENTER, spaceAfter=4)
subtitle = ParagraphStyle("subtitle", fontName="Helvetica", fontSize=10, leading=13, alignment=TA_CENTER,
                          textColor=colors.HexColor("#444444"), spaceAfter=2)
h1 = ParagraphStyle("h1", fontName="Helvetica-Bold", fontSize=12.5, leading=16, spaceBefore=10, spaceAfter=4)
h2 = ParagraphStyle("h2", fontName="Helvetica-Bold", fontSize=10.5, leading=14, spaceBefore=6, spaceAfter=2)
caption = ParagraphStyle("caption", fontName="Times-Italic", fontSize=9, leading=11.5, alignment=TA_JUSTIFY,
                         spaceBefore=3, spaceAfter=10)
abstract = ParagraphStyle("abstract", parent=body, fontSize=10, leading=13, leftIndent=0.8 * cm, rightIndent=0.8 * cm)
cell = ParagraphStyle("cell", fontName="Times-Roman", fontSize=9, leading=11)
cellb = ParagraphStyle("cellb", fontName="Times-Bold", fontSize=9, leading=11)
ref = ParagraphStyle("ref", parent=body, fontSize=9, leading=11.5, leftIndent=0.5 * cm, firstLineIndent=-0.5 * cm,
                     spaceAfter=3, alignment=0)


def P(text, style=body):
    return Paragraph(text, style)


def figure(path, cap, width=W):
    w, h = PILImage.open(path).size
    img = Image(path, width=width, height=width * h / w)
    return KeepTogether([img, P(cap, caption)])


def table(rows, cap, col_widths=None, header_rows=1):
    data = [[P(str(c), cellb if i < header_rows else cell) for c in r] for i, r in enumerate(rows)]
    t = Table(data, colWidths=col_widths, hAlign="CENTER", repeatRows=header_rows)
    t.setStyle(TableStyle([
        ("LINEABOVE", (0, 0), (-1, 0), 0.8, colors.black),
        ("LINEBELOW", (0, header_rows - 1), (-1, header_rows - 1), 0.5, colors.black),
        ("LINEBELOW", (0, -1), (-1, -1), 0.8, colors.black),
        ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
        ("TOPPADDING", (0, 0), (-1, -1), 2), ("BOTTOMPADDING", (0, 0), (-1, -1), 2),
    ]))
    return KeepTogether([P(cap, caption), t, Spacer(1, 8)])


def bullets(items):
    return ListFlowable([ListItem(P(i), leftIndent=12) for i in items], bulletType="bullet", start="-",
                        leftIndent=12, bulletFontName="Times-Roman")


def build(path, story, header):
    def on_page(c, doc):
        c.saveState()
        c.setFont("Helvetica", 8)
        c.setFillColor(colors.HexColor("#666666"))
        c.drawString(2 * cm, A4[1] - 1.2 * cm, header)
        c.drawRightString(A4[0] - 2 * cm, 1.2 * cm, str(doc.page))
        c.restoreState()
    doc = SimpleDocTemplate(path, pagesize=A4, leftMargin=2 * cm, rightMargin=2 * cm,
                            topMargin=1.8 * cm, bottomMargin=1.8 * cm, title=header, author="CML project group")
    doc.build(story, onFirstPage=on_page, onLaterPages=on_page)


REFS = {
    "radich": "Radich JP, Dai H, Mao M, et al. Gene expression changes associated with progression and response in "
              "chronic myeloid leukemia. <i>Proc Natl Acad Sci USA</i> 103, 2794-2799 (2006).",
    "troyanskaya": "Troyanskaya O, Cantor M, Sherlock G, et al. Missing value estimation methods for DNA microarrays. "
                   "<i>Bioinformatics</i> 17, 520-525 (2001).",
    "welch": "Welch BL. The generalization of 'Student's' problem when several different population variances are "
             "involved. <i>Biometrika</i> 34, 28-35 (1947).",
    "bh": "Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple "
          "testing. <i>J R Stat Soc B</i> 57, 289-300 (1995).",
    "ward": "Ward JH. Hierarchical grouping to optimize an objective function. <i>J Am Stat Assoc</i> 58, 236-244 (1963).",
    "tsne": "van der Maaten L, Hinton G. Visualizing data using t-SNE. <i>J Mach Learn Res</i> 9, 2579-2605 (2008).",
    "rf": "Breiman L. Random forests. <i>Machine Learning</i> 45, 5-32 (2001).",
    "sklearn": "Pedregosa F, Varoquaux G, Gramfort A, et al. Scikit-learn: machine learning in Python. "
               "<i>J Mach Learn Res</i> 12, 2825-2830 (2011).",
}
