#!/usr/bin/env bash
# Exports Figure 1 from the first slide of figures/paper/sources/Figure_1_outline.pptx
# as a 180 mm wide, 300 dpi TIFF (white margins removed, content unchanged).
# Requires LibreOffice (soffice), pdftoppm (poppler) and Python with Pillow.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
BUILD="$ROOT/figures/paper/build"
mkdir -p "$BUILD"
soffice --headless --convert-to pdf --outdir "$BUILD" "$ROOT/figures/paper/sources/Figure_1_outline.pptx" >/dev/null
pdftoppm -f 1 -l 1 -r 250 -png -singlefile "$BUILD/Figure_1_outline.pdf" "$BUILD/Figure1_slide"
python3 - "$BUILD/Figure1_slide.png" "$ROOT/figures/paper/Figure1.tif" <<'PY'
import sys
from PIL import Image, ImageChops
Image.MAX_IMAGE_PIXELS = None
im = Image.open(sys.argv[1]).convert("RGB")
l, t, r, b = ImageChops.difference(im, Image.new("RGB", im.size, "white")).convert("L").point(lambda p: 255 if p > 8 else 0).getbbox()
im = im.crop((max(0, l - 20), max(0, t - 20), min(im.width, r + 20), min(im.height, b + 20)))
w = round(180 / 25.4 * 300)
im = im.resize((w, round(im.height * w / im.width)), Image.LANCZOS)
im.save(sys.argv[2], compression="tiff_lzw", dpi=(300, 300))
print(f"Figure1: 180.0 x {im.height / 300 * 25.4:.1f} mm")
PY
