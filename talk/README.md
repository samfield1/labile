# Talk deck (reveal.js)

Open `index.html` in a browser, or serve the folder so speaker notes work:

```bash
cd talk && python3 -m http.server 8000     # then http://127.0.0.1:8000
```

Keys: `S` speaker notes, `F` fullscreen, arrows to move, `O` overview.

- `index.html`: one `<section>` per slide; reorder by moving sections. Speaker notes sit in `<aside class="notes">`.
- `style.css`: the visual system (white slides, gold-to-coral top bar, bold Arial titles, black section slides).
- `img/`: slide figures. Rebuild from the benchmark results with `uv run python talk/make_figures.py`.
- `houkmol.py`: the title-slide TS in CYLview's HoukMol style, rendered with POV-Ray (`micromamba create -n povray -c conda-forge povray`). The view comes from `src/hero_view.xyz`.
- `vendor/reveal/`: reveal.js 6.0.2 (MIT), kept here so the deck runs offline.

No fragments, animations or transitions yet. Add them last.
