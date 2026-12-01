"""Assembles the publication figures (TIFF, 300 dpi, 85 or 180 mm wide).

Run from any directory after figure2_venn.R and figure_heatmaps.R:
    python sources/figures/compose_figures.py
Requires pdftoppm (poppler) and Pillow.
"""
import subprocess
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont, ImageChops

ROOT = Path(__file__).resolve().parents[2]
BUILD = ROOT / "figures" / "paper" / "build"
SRC = ROOT / "figures" / "paper" / "sources"
OUT = ROOT / "figures" / "paper"
DPI = 300
MM = DPI / 25.4
W1, W2 = round(85 * MM), round(180 * MM)
FONT = "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf"
FB = ImageFont.truetype(FONT, round(12 / 72 * DPI))
Image.MAX_IMAGE_PIXELS = None


def render(pdf):
    png = BUILD / (pdf.stem + "_300dpi")
    subprocess.run(["pdftoppm", "-r", str(DPI), "-png", "-singlefile", str(pdf), str(png)], check=True)
    return Image.open(str(png) + ".png").convert("RGB")


def autocrop(im, pad=10):
    diff = ImageChops.difference(im.convert("RGB"), Image.new("RGB", im.size, "white"))
    l, t, r, b = diff.convert("L").point(lambda p: 255 if p > 12 else 0).getbbox()
    return im.crop((max(0, l - pad), max(0, t - pad), min(im.width, r + pad), min(im.height, b + pad)))


def flat(path):
    im = Image.open(path).convert("RGBA")
    bg = Image.new("RGB", im.size, "white")
    bg.paste(im, mask=im.split()[3])
    return autocrop(bg)


def fit_width(im, w):
    if im.width > w:
        im = im.resize((w, round(im.height * w / im.width)), Image.LANCZOS)
    c = Image.new("RGB", (w, im.height), "white")
    c.paste(im, ((w - im.width) // 2, 0))
    return c


def save(im, name):
    im.convert("RGB").save(OUT / f"{name}.tif", compression="tiff_lzw", dpi=(DPI, DPI))
    print(f"{name}: {im.width / MM:.1f} x {im.height / MM:.1f} mm")


LAB = 70
save(fit_width(autocrop(render(BUILD / "Figure2.pdf")), W2), "Figure2")
save(fit_width(autocrop(render(BUILD / "Figure3.pdf")), W1), "Figure3")

# Figure 4: A (nuclear pore complex) above B (heatmap)
A = flat(SRC / "Figure_4A_nups.png")
A = A.resize((W2, round(A.height * W2 / A.width)), Image.LANCZOS)
B = autocrop(render(BUILD / "Figure4B.pdf"))
gap = 40
c = Image.new("RGB", (W2, LAB + A.height + gap + LAB + B.height), "white")
d = ImageDraw.Draw(c)
c.paste(A, (0, LAB)); d.text((0, 0), "A", font=FB, fill="black")
yb = LAB + A.height + gap
d.text((0, yb), "B", font=FB, fill="black")
c.paste(B, (LAB + (W2 - LAB - B.width) // 2, yb + LAB))
save(c, "Figure4")

# Figure 5: A (mucins schematic) beside B (heatmap)
A = flat(SRC / "Figure_5A_mucins.png")
B = autocrop(render(BUILD / "Figure5B.pdf"))
wa = W2 - B.width - LAB * 2 - 20
A = A.resize((wa, round(A.height * wa / A.width)), Image.LANCZOS)
c = Image.new("RGB", (W2, LAB + max(A.height, B.height)), "white")
d = ImageDraw.Draw(c)
c.paste(A, (LAB, LAB)); d.text((0, 0), "A", font=FB, fill="black")
xb = LAB + wa + 20
d.text((xb, 0), "B", font=FB, fill="black")
c.paste(B, (xb + LAB, LAB))
save(c, "Figure5")
