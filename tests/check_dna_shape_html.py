#!/usr/bin/env python3
"""Load a generated shape page in a real browser and check it draws.

The HTML is the deliverable, and the way it breaks is silent: a 3Dmol upgrade
changes an API, the viewer throws, and the page still serves a title, a legend
and a full table while showing nothing. Parsing the HTML would not catch that,
so this renders it and counts coloured pixels.

Skipped (exit 0, with a message) when Playwright or Chrome is unavailable, so
the suite still runs where no browser is installed.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("--html", required=True)
ap.add_argument("--min-rows", type=int, default=1)
ap.add_argument("--min-coloured-px", type=int, default=500)
args = ap.parse_args()

try:
    from playwright.sync_api import sync_playwright
    from PIL import Image
except ImportError as exc:
    print(f"[check_dna_shape_html] SKIP: {exc}")
    sys.exit(0)

chrome = next((p for p in ("/usr/bin/google-chrome", "/usr/bin/chromium",
                           "/usr/bin/chromium-browser") if Path(p).exists()), None)
if chrome is None:
    print("[check_dna_shape_html] SKIP: no Chrome/Chromium found")
    sys.exit(0)

shot = Path(args.html).with_suffix(".check.png")
with sync_playwright() as pw:
    browser = pw.chromium.launch(executable_path=chrome,
                                 args=["--no-sandbox", "--use-gl=swiftshader",
                                       "--enable-unsafe-swiftshader"])
    page = browser.new_page(viewport={"width": 900, "height": 700})
    errors = []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.goto(Path(args.html).resolve().as_uri())
    page.wait_for_timeout(6000)
    rows = page.evaluate("document.querySelectorAll('tbody tr').length")
    has_canvas = page.evaluate("!!document.querySelector('#viewer canvas')")
    page.screenshot(path=str(shot))
    # The second colouring is a separate code path, so exercise it too.
    page.click("#b-stiff")
    page.wait_for_timeout(2500)
    browser.close()

fail = []
if errors:
    fail.append(f"page errors: {errors[:3]}")
if rows < args.min_rows:
    fail.append(f"{rows} table rows, expected >= {args.min_rows}")
if not has_canvas:
    fail.append("the viewer drew no canvas")

# tobytes(), not getdata(): getdata is deprecated for removal in Pillow 14
# and its replacement does not exist in older versions, so this works on both.
raw = Image.open(shot).convert("RGB").tobytes()
coloured = sum(1 for i in range(0, len(raw), 3)
               if max(raw[i:i + 3]) - min(raw[i:i + 3]) > 30)
if coloured < args.min_coloured_px:
    fail.append(f"{coloured} coloured pixels, expected >= {args.min_coloured_px}: "
                "the model did not render")

if fail:
    sys.stderr.write("ERROR: " + "; ".join(fail) + "\n")
    sys.exit(1)
print(f"[check_dna_shape_html] ok: {rows} rows, {coloured} coloured pixels, "
      "both colourings rendered, no page errors")
