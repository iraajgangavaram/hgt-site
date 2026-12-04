#!/usr/bin/env python3
"""Build the illustrated Galaxy walkthrough and printable lab handout.

Requires Pillow and ReportLab (`python -m pip install Pillow reportlab`).
"""

from pathlib import Path

from PIL import Image, ImageDraw, ImageFont
from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import mm
from reportlab.pdfgen import canvas
from reportlab.platypus import Paragraph


ROOT = Path(__file__).resolve().parents[1]
OUT_GIF = ROOT / "docs/images/galaxy-walkthrough.gif"
OUT_PDF = ROOT / "docs/lab-handout.pdf"

NAVY = "#18385A"
BLUE = "#24577B"
TEAL = "#167B78"
INK = "#1F2D3A"
MUTED = "#526373"
PALE = "#F1F6F8"
LINE = "#D6E1E6"
WHITE = "#FFFFFF"


def font(size: int, bold: bool = False) -> ImageFont.FreeTypeFont:
    paths = (
        [
            "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
            "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
            "C:/Windows/Fonts/arialbd.ttf",
        ]
        if bold
        else [
            "/System/Library/Fonts/Supplemental/Arial.ttf",
            "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
            "C:/Windows/Fonts/arial.ttf",
        ]
    )
    for path in paths:
        if Path(path).exists():
            return ImageFont.truetype(path, size)
    raise FileNotFoundError("Install Arial or DejaVu Sans to build the walkthrough GIF")


def text(draw: ImageDraw.ImageDraw, xy, value, size, fill=INK, bold=False):
    draw.text(xy, value, font=font(size, bold), fill=fill)


def ui_frame(number: int, caption: str) -> Image.Image:
    image = Image.new("RGB", (1200, 675), WHITE)
    d = ImageDraw.Draw(image)
    d.rectangle((0, 0, 1200, 58), fill=NAVY)
    text(d, (30, 17), "Galaxy Europe", 24, WHITE, True)
    text(d, (927, 20), "HGT-SITE  |  SYNTHETIC EXAMPLE", 15, "#DDEBF3", True)
    d.rectangle((0, 58, 1200, 612), fill="#F7F9FA")
    d.rectangle((20, 78, 270, 592), fill=WHITE, outline=LINE, width=2)
    text(d, (42, 101), "Tools", 22, NAVY, True)
    d.rounded_rectangle((42, 147, 245, 188), radius=7, fill="#EAF1F5")
    text(d, (56, 158), "Search tools", 16, MUTED)
    text(d, (44, 215), "Genomics", 17, MUTED, True)
    d.rounded_rectangle((40, 244, 248, 292), radius=6, fill=BLUE)
    text(d, (57, 258), "hgt-site", 19, WHITE, True)
    text(d, (45, 326), "History", 17, MUTED, True)
    d.rectangle((292, 78, 1180, 592), fill=WHITE, outline=LINE, width=2)
    d.rectangle((292, 78, 1180, 142), fill=NAVY)
    text(d, (322, 96), "hgt-site", 25, WHITE, True)
    text(d, (322, 171), "Call candidate integration sites", 22, NAVY, True)
    text(d, (322, 207), "Paired reads aligned to a host genome", 16, MUTED)

    if number == 1:
        d.rounded_rectangle((322, 250, 1148, 337), radius=9, fill=PALE, outline=LINE, width=2)
        text(d, (347, 269), "1   Reads aligned to the host genome", 19, INK, True)
        text(d, (347, 302), "Choose a BAM or SAM from your Galaxy history", 16, MUTED)
        d.rounded_rectangle((322, 356, 1148, 443), radius=9, fill=PALE, outline=LINE, width=2)
        text(d, (347, 375), "2   How the foreign reads are identified", 19, INK, True)
        text(d, (347, 408), "Choose per-read taxonomic calls or a donor sequence", 16, MUTED)
        d.rounded_rectangle((322, 462, 1148, 536), radius=9, fill="#E8F3F2", outline="#C8DFDD", width=2)
        text(d, (347, 481), "No local installation required", 18, TEAL, True)
        text(d, (347, 511), "Open the installed tool directly from the HGT-Site docs", 15, MUTED)
    elif number == 2:
        for y, title, filename, color in [
            (250, "Host alignment", "sim.bam", BLUE),
            (356, "Per-read calls", "sim.kraken2.txt", TEAL),
        ]:
            d.rounded_rectangle((322, y, 1148, y + 86), radius=9, fill=PALE, outline=LINE, width=2)
            text(d, (347, y + 15), title, 19, INK, True)
            d.rounded_rectangle((785, y + 18, 1122, y + 66), radius=7, fill=WHITE, outline=LINE, width=2)
            text(d, (804, y + 31), filename, 17, color, True)
        d.rounded_rectangle((322, 462, 1148, 536), radius=9, fill="#E8F3F2", outline="#C8DFDD", width=2)
        text(d, (347, 480), "Host taxonomy ID", 18, TEAL, True)
        text(d, (780, 480), "9606  ·  human", 18, INK, True)
        text(d, (347, 511), "The example files are synthetic and read names must match.", 15, MUTED)
    else:
        d.rounded_rectangle((322, 250, 1148, 326), radius=9, fill="#E8F3F2", outline="#C8DFDD", width=2)
        text(d, (347, 270), "Three outputs are added to your history", 20, TEAL, True)
        text(d, (347, 301), "Candidate table  ·  BED of passing sites  ·  VCF with filter status", 16, MUTED)
        d.rounded_rectangle((322, 346, 1148, 536), radius=8, fill=WHITE, outline=LINE, width=2)
        outputs = [
            ("Candidate sites table", "Every candidate with evidence and PASS or filter reasons", TEAL),
            ("BED", "Only the sites that passed all filters", BLUE),
            ("VCF", "All candidates with their filter status", BLUE),
        ]
        for i, (name, detail, color) in enumerate(outputs):
            y = 366 + i * 52
            if i:
                d.line((342, y - 10, 1128, y - 10), fill=LINE, width=1)
            text(d, (347, y), name, 17, color, True)
            text(d, (605, y + 2), detail, 15, MUTED)

    d.rectangle((0, 612, 1200, 675), fill=NAVY)
    text(d, (32, 625), f"{number} / 3    {caption}", 22, WHITE, True)
    text(d, (871, 634), "Illustration, not a live screen recording", 14, "#DDEBF3")
    return image


def make_gif() -> None:
    frames = [
        ui_frame(1, "Open hgt-site in Galaxy"),
        ui_frame(2, "Choose matching input files"),
        ui_frame(3, "Inspect the table and tracks"),
    ]
    frames[0].save(
        OUT_GIF,
        save_all=True,
        append_images=frames[1:],
        duration=[3200, 4200, 4200],
        loop=0,
        optimize=True,
        disposal=2,
    )


def para(c, markup, x, top, width, style, max_height=100):
    p = Paragraph(markup, style)
    w, h = p.wrap(width, max_height)
    p.drawOn(c, x, top - h)
    return top - h


def make_pdf() -> None:
    page_w, page_h = A4
    c = canvas.Canvas(str(OUT_PDF), pagesize=A4, pageCompression=1)
    c.setTitle("HGT-Site Lab Quickstart")
    c.setAuthor("HGT-Site")
    c.setSubject("One-page guide to trying HGT-Site in Galaxy")
    margin = 16 * mm
    content_w = page_w - 2 * margin

    c.setFillColor(colors.HexColor(NAVY))
    c.rect(0, page_h - 48 * mm, page_w, 48 * mm, stroke=0, fill=1)
    c.setFillColor(colors.HexColor("#9ED6D0"))
    c.setFont("Helvetica-Bold", 9)
    c.drawString(margin, page_h - 15 * mm, "HGT-SITE  /  LAB QUICKSTART")
    c.setFillColor(colors.white)
    c.setFont("Helvetica-Bold", 21)
    c.drawString(margin, page_h - 27 * mm, "From aligned reads to candidate sites")
    c.setFillColor(colors.HexColor("#DDEBF3"))
    c.setFont("Helvetica", 10)
    c.drawString(margin, page_h - 37 * mm, "A browser-based first run for integration-site triage")

    normal = ParagraphStyle(
        "normal", fontName="Helvetica", fontSize=9, leading=13,
        textColor=colors.HexColor(INK), alignment=TA_LEFT, spaceAfter=0,
    )
    small = ParagraphStyle(
        "small", parent=normal, fontSize=8.4, leading=11.2,
        textColor=colors.HexColor(MUTED),
    )
    hstyle = ParagraphStyle(
        "h", fontName="Helvetica-Bold", fontSize=12, leading=15,
        textColor=colors.HexColor(NAVY),
    )

    y = page_h - 60 * mm
    intro = "hgt-site tests whether groups of foreign reads point to a host position more often than expected from contamination and library-prep chimeras. Try the synthetic example first, then decide whether the workflow fits your data."
    y = para(c, intro, margin, y, content_w, normal, 50) - 5 * mm

    cards = [
        (
            "Open the browser tool",
            'Go to <link href="https://usegalaxy.eu/?tool_id=toolshed.g2.bx.psu.edu%2Frepos%2Fiuc%2Fhgt_site%2Fhgt_site_call" color="#167B78"><b>HGT-Site on usegalaxy.eu</b></link>. No local install is needed. Sign in if you want to save the history between sessions.',
        ),
        (
            "Provide matching inputs",
            "Select a paired-read host alignment (BAM or SAM) and one of: per-read taxonomic calls for unmapped reads, or a FASTA of the sequence you want to find. With classifier calls, the read names must match the alignment. Use the host's NCBI taxid (human: 9606; mouse: 10090).",
        ),
        (
            "Run and inspect all three outputs",
            "The candidate table keeps every site and explains why it passed or failed. BED contains passing sites; VCF contains all candidates and their filter status. Read <b>n_pairs</b> beside <b>expected_pairs</b>, check the q-value and taxon fraction, and look for split reads.",
        ),
    ]
    for index, (heading, body) in enumerate(cards):
        card_h = 40 * mm
        c.setFillColor(colors.HexColor(PALE))
        c.setStrokeColor(colors.HexColor(LINE))
        c.roundRect(margin, y - card_h, content_w, card_h, 3 * mm, stroke=1, fill=1)
        c.setFillColor(colors.HexColor(TEAL))
        c.circle(margin + 8 * mm, y - 8 * mm, 3.5 * mm, stroke=0, fill=1)
        c.setFillColor(colors.white)
        c.setFont("Helvetica-Bold", 9)
        c.drawCentredString(margin + 8 * mm, y - 9 * mm, str(index + 1))
        para(c, heading, margin + 16 * mm, y - 4 * mm, content_w - 22 * mm, hstyle, 25)
        para(c, body, margin + 16 * mm, y - 14 * mm, content_w - 22 * mm, normal, 80)
        y -= card_h + 4 * mm

    callout_h = 26 * mm
    c.setFillColor(colors.HexColor("#E7F2F1"))
    c.roundRect(margin, y - callout_h, content_w, callout_h, 3 * mm, stroke=0, fill=1)
    para(c, "A passing site is a candidate for follow-up, not confirmation of an integration.", margin + 5 * mm, y - 5 * mm, content_w - 10 * mm, hstyle, 25)
    para(c, "hgt-site has been tested on simulated reads from real genomes; it has not been validated on real sequencing data with confirmed integrations.", margin + 5 * mm, y - 14 * mm, content_w - 10 * mm, small, 30)
    y -= callout_h + 5 * mm

    c.setFillColor(colors.HexColor(NAVY))
    c.setFont("Helvetica-Bold", 9)
    c.drawString(margin, y, "Learn the interface with the synthetic walkthrough")
    c.setFillColor(colors.HexColor(MUTED))
    c.setFont("Helvetica", 8.3)
    c.drawString(margin, y - 5 * mm, "iraajgangavaram.github.io/hgt-site/galaxy-quickstart/")
    c.setFillColor(colors.HexColor(TEAL))
    c.setFont("Helvetica-Bold", 8.5)
    c.drawRightString(page_w - margin, y - 5 * mm, "Feedback form: no sequence files or identifiers")
    c.linkURL("https://iraajgangavaram.github.io/hgt-site/galaxy-quickstart/", (margin, y - 8 * mm, margin + 90 * mm, y + 2 * mm), relative=0, thickness=0)
    c.linkURL("https://github.com/iraajgangavaram/hgt-site/issues/new?template=first_run_feedback.yml", (page_w - margin - 74 * mm, y - 8 * mm, page_w - margin, y + 2 * mm), relative=0, thickness=0)

    footer = "Before uploading private data, check the Galaxy server's data policy and your institution's rules."
    c.setStrokeColor(colors.HexColor(LINE))
    c.line(margin, 17 * mm, page_w - margin, 17 * mm)
    c.setFillColor(colors.HexColor(MUTED))
    c.setFont("Helvetica", 8)
    c.drawString(margin, 12 * mm, footer)
    c.setFillColor(colors.HexColor(TEAL))
    c.setFont("Helvetica-Bold", 8)
    c.drawRightString(page_w - margin, 12 * mm, "hgt-site  |  MIT licence")
    c.save()


if __name__ == "__main__":
    OUT_GIF.parent.mkdir(parents=True, exist_ok=True)
    OUT_PDF.parent.mkdir(parents=True, exist_ok=True)
    make_gif()
    make_pdf()
