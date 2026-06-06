#!/usr/bin/env python3
"""Assemble the self-contained dental biofilm explorer.

Injects the community data (demo_dental/dental_network.json) and app.js into
_template.html to produce a single standalone HTML file that runs offline in any
browser (only external dependency is d3, loaded from a CDN).

Regenerate the data with:
    python scripts/export_network.py sgo ssa sor aos smu vpr fnu pit aat pgi tfo tde \
           --out frontend/../demo_dental/dental_network.json
(or see the README). Then:
    python frontend/build.py
"""
import os, pathlib
here = pathlib.Path(__file__).parent
data = (here.parent / "demo_dental" / "dental_network.json").read_text()
app = (here / "app.js").read_text()
tpl = (here / "_template.html").read_text()
html = tpl.replace("__DATA__", data).replace(
    '<script src="app.js"></script>', "<script>\n" + app + "\n</script>")
out = here / "dental_biofilm_explorer.html"
out.write_text(html)
print(f"wrote {out} ({len(html)/1024:.0f} KB)")
