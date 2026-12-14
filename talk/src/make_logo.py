# labile logo: a pi bond built from two Scripps marks (each already a p orbital) standing on the two
# carbons of an alkene, the molecular plane cutting through their waists. Top lobes gold, bottom lobes
# coral (opposite phase). Input: favicon-180.png (the mark, from make_favicons.py). Output: logo.png.
# Run from the repo root:  python3 talk/src/make_logo.py
import numpy as np
from PIL import Image, ImageDraw, ImageFilter

S = 4                      # supersample
W, H = 900 * S, 600 * S
GOLD, CORAL = (255, 204, 51), (239, 99, 79)
PLANE, EDGE, INK = (226, 230, 236), (150, 156, 166), (25, 25, 25)

src = np.asarray(Image.open("favicon-180.png"))[:, :, 3].astype(float) / 255
ys, xs = np.nonzero(src > 0.5)
src = src[ys.min():ys.max() + 1, xs.min():xs.max() + 1]
h0, w0 = src.shape
# waist = narrowest row between the big lobe and the loop
widths = (src > 0.5).sum(1)
lo, hi = int(0.45 * h0), int(0.85 * h0)
waist = lo + int(np.argmin(widths[lo:hi]))

mh = int(330 * S)
scale = mh / h0
mw = int(w0 * scale)
mask = Image.fromarray((src * 255).astype(np.uint8)).resize((mw, mh), Image.LANCZOS)
mask = mask.filter(ImageFilter.GaussianBlur(1.5 * S)).point(lambda v: 0 if v < 100 else 255 if v > 155 else (v - 100) * 255 // 55)
wy = int(waist * scale)    # waist row in the scaled mark

# where the waist sits on the canvas, and carbon spacing (lobes overlap a little: the pi overlap)
cy = wy + int(30 * S)
dx = int(0.42 * mw)
cxs = [W // 2 - dx, W // 2 + dx]
# column of the waist centre inside the mark
mrow = np.asarray(mask)[wy] > 128
wx = int(np.nonzero(mrow)[0].mean())


def lobe(part, colour, x):
    m = np.asarray(mask).copy()
    if part == "top":
        m[wy:] = 0
    else:
        m[:wy] = 0
    layer = Image.new("RGBA", (W, H), colour + (0,))
    a = Image.new("L", (W, H), 0)
    a.paste(Image.fromarray(m), (x - wx, cy - wy))
    layer.putalpha(a)
    # thin darker rim so two overlapping lobes stay readable as two marks
    rim = a.filter(ImageFilter.MaxFilter(2 * (S // 2) * 2 + 1))
    rim_layer = Image.new("RGBA", (W, H), tuple(int(c * 0.78) for c in colour) + (0,))
    rim_layer.putalpha(rim)
    return rim_layer, layer


img = Image.new("RGBA", (W, H), (255, 255, 255, 0))
for x in cxs:                                   # bottom lobes, under the plane
    for lay in lobe("bottom", CORAL, x):
        img.alpha_composite(lay)

# molecular plane in perspective
pw, pd = int(dx + 0.62 * mw), int(55 * S)
skew = int(95 * S)
quad = [(W // 2 - pw - skew, cy + pd), (W // 2 + pw - skew, cy + pd), (W // 2 + pw + skew, cy - pd), (W // 2 - pw + skew, cy - pd)]
pl = Image.new("RGBA", (W, H), (0, 0, 0, 0))
d = ImageDraw.Draw(pl)
d.polygon(quad, fill=PLANE + (190,), outline=EDGE + (255,), width=3 * S)
img.alpha_composite(pl)

for x in cxs:                                   # top lobes, over the plane
    for lay in lobe("top", GOLD, x):
        img.alpha_composite(lay)


# sigma skeleton on the plane: C=C plus four substituents
d = ImageDraw.Draw(img)
r_c, r_h, bw = 26 * S, 15 * S, 10 * S
subs = []
for x, sgn in zip(cxs, (-1, 1)):
    for v in (-1, 1):
        subs.append(((x, cy), (x + sgn * int(0.62 * dx) - v * int(0.55 * skew), cy + v * int(0.55 * pd))))  # in-plane: depth runs along (-skew, +pd)
for a_, b_ in subs:
    d.line([a_, b_], fill=INK, width=bw)
    d.ellipse([b_[0] - r_h, b_[1] - r_h, b_[0] + r_h, b_[1] + r_h], fill=(245, 245, 245), outline=INK, width=3 * S)
d.line([(cxs[0], cy), (cxs[1], cy)], fill=INK, width=bw)
# second line of the C=C, offset in the plane toward the back and inset from the atoms
n = np.hypot(skew, pd)
ox, oy = 0.6 * pd * skew / n, -0.6 * pd * pd / n
inset = 0.28 * (cxs[1] - cxs[0])
d.line([(cxs[0] + inset + ox, cy + oy), (cxs[1] - inset + ox, cy + oy)], fill=INK, width=bw)
for x in cxs:
    d.ellipse([x - r_c, cy - r_c, x + r_c, cy + r_c], fill=(70, 70, 70), outline=INK, width=3 * S)


bbox = img.getbbox()
img = img.crop(bbox)
img = img.resize((img.width // S, img.height // S), Image.LANCZOS)
img.save("logo.png")
print("logo.png", img.size)
