# labile logo: the wordmark "labile" in Arial Bold with a heavy reaction-energy curve riding over it.
# The curve is flat over "la", rises to a single barrier over the i and falls back; a coral dot floats
# over the summit (the transition state), so it also stands in for the dot of the i.
# Gold #FFC951 strokes and wordmark for dark backgrounds (GitHub dark, the app sidebar); --ink dark
# gives near-black #111 for light backgrounds. The coral dot (#EF634F) is the same in both.
# Self-contained: no input files. Run from the repo root:
#   python3 talk/src/make_logo.py [OUT.png] [--ink gold|dark] [--width 800]
import argparse
import os

import numpy as np
from PIL import Image, ImageDraw, ImageFont

ap = argparse.ArgumentParser()
ap.add_argument("out", nargs="?", default="logo.png")
ap.add_argument("--ink", choices=("gold", "dark"), default="gold")
ap.add_argument("--width", type=int, default=800, help="output width in px, margin included")
args = ap.parse_args()

GOLD, DARK, CORAL = (255, 201, 81), (17, 17, 17), (239, 99, 79)
INK = GOLD if args.ink == "gold" else DARK
FONT = next(f for f in ["/mnt/c/Windows/Fonts/arialbd.ttf",                      # Arial Bold (read only)
                        "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf",
                        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"] if os.path.exists(f))
K = 2048                       # working scale: the word is set at K/2 px, everything else scales with K
TEXT = "labile"


def g(x, m, s):
    return np.exp(-((x - m) / s) ** 2)


def stroke(d, pts, w, col):
    """Round-capped stroke as densely stamped disks (PIL's wide line leaves hairline gaps on curves)."""
    seg = np.r_[0, np.cumsum(np.hypot(*np.diff(pts, axis=0).T))]
    s = np.arange(0, seg[-1] + 1e-6, max(1.0, w / 12))
    r = w / 2
    for x, y in zip(np.interp(s, seg, pts[:, 0]), np.interp(s, seg, pts[:, 1])):
        d.ellipse([x - r, y - r, x + r, y + r], fill=col)


f = ImageFont.truetype(FONT, int(0.5 * K))
asc, desc = f.getmetrics()
cap = -f.getbbox("l", anchor="ls")[1]                       # ascender height of the l
word_w = int(sum(f.getlength(ch) for ch in TEXT))
i_x = sum(f.getlength(ch) for ch in TEXT[:TEXT.index("i")]) + f.getlength("i") / 2

pad = 0.15 * K
img = Image.new("RGBA", (int(word_w + 2 * pad), int(asc + desc + 0.9 * K)), (0, 0, 0, 0))
d = ImageDraw.Draw(img)
wy = int(0.75 * K)
x = pad
for ch in TEXT:                # letter by letter, so the i sits exactly where i_x says
    d.text((x, wy + asc), ch, font=f, fill=INK, anchor="ls")
    x += f.getlength(ch)

# the energy curve: flat line just above the ascenders, one Gaussian barrier centred over the i
w = 0.07 * K
y_line = wy + asc - cap - 0.12 * K
xs = np.linspace(pad * 0.4, pad + word_w + pad * 0.6, 1600)
ys = y_line - 0.30 * K * g(xs, pad + i_x, 0.16 * K)
pts = np.column_stack([xs, ys])
stroke(d, pts, w, INK)

# transition-state dot floating over the summit
x, y = pts[int(np.argmin(pts[:, 1]))]
r = 0.055 * K
cy = y - r * 1.9
d.ellipse([x - r, cy - r, x + r, cy + r], fill=CORAL)

# trim to the ink, even margin, scale to the requested width
img = img.crop(img.getbbox())
m = int(0.03 * img.width)
out = Image.new("RGBA", (img.width + 2 * m, img.height + 2 * m), (0, 0, 0, 0))
out.alpha_composite(img, (m, m))
out = out.resize((args.width, round(args.width * out.height / out.width)), Image.LANCZOS)
out.save(args.out)
print(args.out, out.size)
