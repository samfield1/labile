"""Cache per-page text of every PDF under data/ts20/raw as data/ts20/text/<dir>/<stem>.json.
One PDF at a time (memory). Usage: python pdf_text.py"""
import json
import sys
from pathlib import Path

import pypdf

ROOT = Path(__file__).resolve().parents[2] / "data" / "ts20"
for pdf in sorted((ROOT / "raw").rglob("*.pdf")):
    out = ROOT / "text" / pdf.parent.name / (pdf.stem[:60] + ".json")
    if out.exists():
        continue
    out.parent.mkdir(parents=True, exist_ok=True)
    try:
        pages = [p.extract_text() or "" for p in pypdf.PdfReader(str(pdf)).pages]
    except Exception as e:  # noqa: BLE001
        print("FAIL", pdf, e, file=sys.stderr)
        continue
    out.write_text(json.dumps({"pdf": str(pdf.relative_to(ROOT)), "pages": pages}))
    print(f"{len(pages):4d} pages  {sum(map(len, pages)) // 1000:6d} kchar  {pdf.relative_to(ROOT)}", flush=True)
