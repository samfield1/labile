# Favicons: the Scripps Research mark stood on end like a p orbital, larger lobe filled; talk variant adds a T.
# Input: the square Scripps Research logo JPG (not in the repo). Run from the folder that holds scripps.jpg.
from PIL import Image, ImageDraw, ImageFont
import numpy as np
from collections import deque
im = Image.open('scripps.jpg').convert('RGB')
a = np.asarray(im).astype(int)
# soft yellow coverage (anti-aliased edges): how far from white toward the logo yellow
Y = np.array([255, 204, 51])
cov = np.clip((255 - a[:, :, 2]) / (255 - Y[2]), 0, 1)
cov[:, 300:] = 0
m = cov > 0.5
ys, xs = np.nonzero(m)
y0, y1, x0, x1 = ys.min() - 6, ys.max() + 7, xs.min() - 6, xs.max() + 7
m = m[y0:y1, x0:x1]; cov = cov[y0:y1, x0:x1]
free = ~m
lab = np.zeros(m.shape, int); n = 0; info = {}
H, W = m.shape
for i, j in zip(*np.nonzero(free)):
    if lab[i, j]:
        continue
    n += 1; q = deque([(i, j)]); lab[i, j] = n; c = 0; edge = False
    while q:
        u, v = q.popleft(); c += 1
        if u in (0, H - 1) or v in (0, W - 1):
            edge = True
        for du, dv in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            p, r = u + du, v + dv
            if 0 <= p < H and 0 <= r < W and free[p, r] and not lab[p, r]:
                lab[p, r] = n; q.append((p, r))
    info[n] = (c, edge)
holes = {k: c for k, (c, e) in info.items() if not e and c > 50}
print('holes', holes)
big = max(holes, key=holes.get)
alpha = cov.copy()
f = lab == big
for _ in range(3):  # grow the fill under the anti-aliased inner edge so no seam shows
    f = f | np.roll(f, 1, 0) | np.roll(f, -1, 0) | np.roll(f, 1, 1) | np.roll(f, -1, 1)
alpha[f] = 1.0
rgba = np.zeros((H, W, 4), 'uint8'); rgba[..., :3] = Y; rgba[..., 3] = (alpha * 255).astype('uint8')
mark = Image.fromarray(rgba, 'RGBA').rotate(90, expand=True, resample=Image.BICUBIC)
S = int(max(mark.size) * 1.08)
can = Image.new('RGBA', (S, S), (0, 0, 0, 0)); can.paste(mark, ((S - mark.width) // 2, (S - mark.height) // 2), mark)
can = can.resize((512, 512), Image.LANCZOS)
can.save('favicon-512.png')
# talk variant: bold T over the orbital, dark with a white halo so it reads on light and dark tabs
t = can.copy(); d = ImageDraw.Draw(t)
font = ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf', 300)
d.text((256, 268), 'T', font=font, anchor='mm', fill=(20, 20, 20, 255), stroke_width=22, stroke_fill=(255, 255, 255, 255))
t.save('favicon-talk-512.png')
for name, img in (('favicon', can), ('favicon-talk', t)):
    img.save(f'{name}.ico', sizes=[(16, 16), (32, 32), (48, 48)])
    img.resize((180, 180), Image.LANCZOS).save(f'{name}-180.png')
    img.resize((32, 32), Image.LANCZOS).save(f'{name}-32.png')
# preview: 512 + actual 32 px and 16 px on white and dark
pv = Image.new('RGB', (1100, 560), 'white')
for k, img in enumerate((can, t)):
    bg = Image.new('RGBA', img.size, 'white'); bg.alpha_composite(img); pv.paste(bg.convert('RGB').resize((256, 256)), (20 + k * 540, 20))
    for s, x in ((32, 300), (16, 350)):
        for bgc, y in (('white', 40), ('#202124', 100)):
            tile = Image.new('RGBA', (s + 8, s + 8), bgc); sm = img.resize((s, s), Image.LANCZOS); tile.alpha_composite(sm, (4, 4))
            pv.paste(tile.convert('RGB').resize(((s + 8) * 3, (s + 8) * 3), Image.NEAREST), (x + k * 540 - 20, y + (0 if s == 32 else 260)))
pv.save('preview.png')
