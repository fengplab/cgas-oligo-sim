#!/usr/bin/env python3
"""One page listing every oligo's shape, sortable, linking to each 3D model.

Reads dna_shape_summary.tsv as written by dna_shape.py and writes
dna_shape_index.html beside it. Values are rendered as text from the table, so
the page adds no numbers of its own: everything here can be checked against
the TSV.
"""
from __future__ import annotations

import argparse
import csv
import html
import sys
from pathlib import Path

# Shown in this order; anything else in the TSV is still reachable there.
COLUMNS = [
    ("sequence_id", "oligo", "the oligo, as named in the panel"),
    ("length_bp", "bp", "length in base pairs"),
    ("net_bend_deg", "net bend&deg;", "direction change end to end: how COHERENT the bending is"),
    ("total_bend_deg", "total bend&deg;", "every per-bp bend added up, ignoring direction"),
    ("end_to_end_over_contour", "e2e/contour", "1.0 is a straight rod"),
    ("max_bend_deg", "max bend&deg;", "largest single-bp bend"),
    ("max_bend_at_bp", "at bp", "where that bend is"),
    ("mean_k_axis", "mean k", "mean bending stiffness; lower is floppier"),
    ("min_k_axis", "min k", "stiffness at the floppiest bp"),
    ("softest_bp", "softest bp", "where that is"),
    ("n_atracts", "A-tracts", "runs of A.T base pairs with no TpA step"),
    ("atract_bp", "A-tract bp", "total bases inside A-tracts"),
    ("atract_phasing_score", "phasing", "0-1; needs >= 2 tracts, blank otherwise"),
]


def die(msg: str) -> None:
    sys.stderr.write(f"ERROR: {msg}\n")
    sys.exit(1)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--summary", required=True, help="dna_shape_summary.tsv")
    ap.add_argument("--out", required=True, help="dna_shape_index.html")
    args = ap.parse_args()

    path = Path(args.summary)
    if not path.is_file():
        die(f"{path}: no such file")
    rows = list(csv.DictReader(path.open(), delimiter="\t"))
    if not rows:
        die(f"{path}: no oligos; nothing to show")
    missing = [c for c, _, _ in COLUMNS if c not in rows[0]]
    if missing:
        die(f"{path}: missing column(s) {missing}")

    head = "".join(f'<th title="{html.escape(t, quote=True)}">{lab}</th>'
                   for _, lab, t in COLUMNS)
    body = []
    for r in rows:
        sid = r["sequence_id"]
        cells = []
        for col, _, _ in COLUMNS:
            v = r[col]
            if col == "sequence_id":
                cells.append(f'<td class="id"><a href="oligos/{html.escape(sid)}'
                             f'_shape.html">{html.escape(sid)}</a></td>')
            else:
                try:
                    num = float(v)
                    cells.append(f'<td data-v="{num}">{num:.4g}</td>')
                except ValueError:
                    cells.append(f'<td data-v="-1e30">{html.escape(v)}</td>')
        body.append("<tr>" + "".join(cells) + "</tr>")

    Path(args.out).write_text(f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><title>DNA shape: panel</title>
<style>
 body{{font:14px/1.5 system-ui,sans-serif;margin:1.5rem;color:#141413;background:#faf9f7}}
 h1{{font-size:1.25rem;margin:0 0 .2rem}} p{{max-width:760px;color:#73726c}}
 table{{border-collapse:collapse;margin-top:1rem;font-size:13px;background:#fff}}
 th,td{{border:1px solid #e3e1dc;padding:3px 9px;text-align:right}}
 th{{background:#f0efea;cursor:pointer;user-select:none;white-space:nowrap}}
 th:hover{{background:#e7e5df}} td.id,th:first-child{{text-align:left}}
 a{{color:#1b5742}}
</style></head><body>
<h1>DNA shape across the panel</h1>
<p>Intrinsic curvature and bendability from 3SPN.2C, computed from each
sequence alone &mdash; no simulation and no protein. A high <em>total</em>
bend with a low <em>net</em> bend is a wavy oligo that ends up straight;
high in both is a genuinely curved one. Click an oligo for its 3D model, or a
column heading to sort. Every value here is a column of
<code>dna_shape_summary.tsv</code>; hover a heading for what it means.</p>
<table id="t"><thead><tr>{head}</tr></thead><tbody>
{chr(10).join(body)}
</tbody></table>
<script>
document.querySelectorAll('#t th').forEach(function(th,i){{
  var asc=false;
  th.onclick=function(){{
    asc=!asc;
    var tb=document.querySelector('#t tbody');
    var rows=Array.prototype.slice.call(tb.rows);
    rows.sort(function(a,b){{
      var x=a.cells[i].dataset.v, y=b.cells[i].dataset.v;
      if(x===undefined||y===undefined){{
        x=a.cells[i].textContent; y=b.cells[i].textContent;
        return asc? x.localeCompare(y) : y.localeCompare(x);
      }}
      return asc? x-y : y-x;
    }});
    rows.forEach(function(r){{tb.appendChild(r);}});
  }};
}});
</script></body></html>
""")
    print(f"[dna_shape_gallery] {len(rows)} oligo(s) -> {args.out}")


if __name__ == "__main__":
    main()
