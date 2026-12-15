# labile mark: the Scripps loop stood on end like a p orbital, OUTLINE ONLY (neither lobe filled),
# gold stroke with a thin black outline so it reads on light tabs too.
# Source: the official stacked global lockup (FLAT gold loop), cropped to the loop.
import sys
from PIL import Image, ImageDraw
import numpy as np
src, out = sys.argv[1], sys.argv[2]
a = np.asarray(Image.open(src).convert('RGBA')).astype(float)
Y = np.array([255, 201, 81])  # Infinity Gold
# gold coverage: alpha times closeness to gold (wordmark is black, so blue channel separates)
gold = (a[..., 0] > 150) & (a[..., 2] < 170)
ys, xs = np.nonzero(gold & (a[..., 3] > 128))
y0, y1, x0, x1 = ys.min() - 8, ys.max() + 9, xs.min() - 8, xs.max() + 9
cov = (a[y0:y1, x0:x1, 3] / 255) * gold[y0:y1, x0:x1]
rgba = np.zeros(cov.shape + (4,), 'uint8'); rgba[..., :3] = Y; rgba[..., 3] = (cov * 255).astype('uint8')
mark = Image.fromarray(rgba, 'RGBA').rotate(90, expand=True, resample=Image.BICUBIC)
S = int(max(mark.size) * 1.16)   # room for the outline
can = Image.new('RGBA', (S, S), (0, 0, 0, 0)); can.paste(mark, ((S - mark.width) // 2, (S - mark.height) // 2), mark)
gold_a = can.getchannel('A')


def render(n, outline_px=1.0):
    """The mark at n px with a black outline about outline_px wide at that size (drawn at 4x, then reduced)."""
    k = 4 * n
    a = np.asarray(gold_a.resize((k, k), Image.LANCZOS)).astype(float) / 255
    r = max(1, round(outline_px * 4))
    yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
    disk = (yy ** 2 + xx ** 2) <= r * r
    pad = np.pad(a, r)
    dil = np.zeros_like(a)
    for dy, dx in zip(*np.nonzero(disk)):   # circular dilation of the coverage
        dil = np.maximum(dil, pad[dy:dy + k, dx:dx + k])
    out = np.zeros((k, k, 4))
    out[..., 3] = dil * 255
    out[..., :3] = (Y * a[..., None]) / np.maximum(dil[..., None], 1e-6)   # gold over black, premultiplied by coverage
    img = Image.fromarray(np.clip(out, 0, 255).astype('uint8'), 'RGBA')
    return img.resize((n, n), Image.LANCZOS)


big = render(512, outline_px=12)
big.save(f'{out}/mark-512.png')
render(64, 1.5).save(f'{out}/mark-64.png')


def tile(n, outline_px):
    """Favicon: the mark on a black square, so it reads the same on every tab colour."""
    k = 8 * n   # rounded square drawn at 8x for a smooth corner, radius ~22% of the side (app-icon style)
    sq = Image.new('L', (k, k), 0)
    ImageDraw.Draw(sq).rounded_rectangle([0, 0, k - 1, k - 1], radius=int(0.22 * k), fill=255)
    t = Image.new('RGBA', (n, n), (0, 0, 0, 0))
    t.putalpha(sq.resize((n, n), Image.LANCZOS))
    t.alpha_composite(render(n, outline_px))
    return t


tile(180, 4).save(f'{out}/favicon-180.png')
tile(32, 1).save(f'{out}/favicon-32.png')
ico = {n: tile(n, 1) for n in (16, 32, 48)}
ico[48].save(f'{out}/favicon.ico', sizes=[(16, 16), (32, 32), (48, 48)], append_images=[ico[16], ico[32]])
can = big
pv = Image.new('RGB', (760, 300), 'black')
pv.paste(Image.alpha_composite(Image.new('RGBA', can.size, 'black'), can).convert('RGB').resize((256, 256)), (20, 20))
pv.paste(Image.alpha_composite(Image.new('RGBA', can.size, 'white'), can).convert('RGB').resize((256, 256)), (300, 20))
for s, x in ((32, 600), (16, 660)):
    for bgc, y in (('white', 40), ('#202124', 140)):
        t = Image.new('RGBA', (s + 8, s + 8), bgc); t.alpha_composite(can.resize((s, s), Image.LANCZOS), (4, 4))
        pv.paste(t.convert('RGB').resize(((s + 8) * 2, (s + 8) * 2), Image.NEAREST), (x, y))
pv.save(f'{out}/preview.png')
