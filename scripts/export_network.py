#!/usr/bin/env python3
"""
Export a community's KO network as compact JSON for the interactive explorer.

Produces {organisms, kos, koOrg (bitmask/KO), rxnKos (reactions linking >=2 KOs)}.
Works with the live KEGG client or a local export (only KO-Reaction needed).

Examples
--------
  python scripts/export_network.py sgo ssa sor aos smu vpr fnu pit aat pgi tfo tde \
         --names --meta frontend/dental_meta.json --out demo_dental/dental_network.json
  python scripts/export_network.py --local /data/exports eco bsu buc --out net.json

Then rebuild the standalone page with:  python frontend/build.py
"""
import argparse, json, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from info_net import KeggClient
from info_net.network import KoMaps
from info_net.local_data import LocalKeggData

# fallback categorical palette (distinct hues) when no --meta colours given
PALETTE = ["#57e0bd","#3fb6d3","#7bd389","#f2c14e","#f0a35e","#ef8354",
           "#e85d75","#c05299","#d1495b","#b33951","#8c2f39","#6a4c93",
           "#4d908e","#9bc53d","#e0b1cb","#5bc0eb"]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("organisms", nargs="*")
    ap.add_argument("--orgs-file")
    ap.add_argument("--local", metavar="DATA_DIR")
    ap.add_argument("--names", action="store_true", help="use KEGG species names")
    ap.add_argument("--meta", help="JSON {code:{name,role,color}} overrides")
    ap.add_argument("--out", default="network.json")
    args = ap.parse_args()

    orgs = list(args.organisms)
    if args.orgs_file:
        with open(args.orgs_file) as f:
            orgs += [l.strip() for l in f if l.strip() and not l.startswith("#")]
    if not orgs:
        ap.error("provide organism codes")

    if args.local:
        client = LocalKeggData(os.path.join(args.local, "ko_reaction.tsv"),
                               os.path.join(args.local, "kegg_org_gene_ko_tsv.gz"))
    else:
        client = KeggClient()
    maps = KoMaps.load(client)

    meta = json.load(open(args.meta)) if args.meta else {}
    names = {}
    if args.names and not args.local:
        import requests
        txt = requests.get("https://rest.kegg.jp/list/organism", timeout=60,
                           headers={"User-Agent": "infonet/1.0"}).text
        for ln in txt.splitlines():
            c = ln.split("\t")
            if len(c) >= 3:
                names[c[1]] = c[2]

    ko_sets = {o: set(client.organism_kos(o)) for o in orgs}
    union = sorted(set().union(*ko_sets.values()))
    idx = {k: i for i, k in enumerate(union)}
    ko_org = [0] * len(union)
    for b, o in enumerate(orgs):
        for k in ko_sets[o]:
            ko_org[idx[k]] |= (1 << b)
    rxn2 = {}
    for k in union:
        for r in maps.reaction.get(k, ()):
            rxn2.setdefault(r, []).append(idx[k])
    rxn_kos = sorted([sorted(v) for v in rxn2.values() if len(v) >= 2])

    organisms = []
    for b, o in enumerate(orgs):
        m = meta.get(o, {})
        organisms.append({
            "code": o,
            "name": m.get("name") or names.get(o, o),
            "role": m.get("role", ""),
            "color": m.get("color", PALETTE[b % len(PALETTE)]),
        })
    data = {"organisms": organisms, "kos": union, "koOrg": ko_org, "rxnKos": rxn_kos}
    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    json.dump(data, open(args.out, "w"))
    print(f"{len(orgs)} organisms · {len(union):,} KOs · "
          f"{len(rxn_kos)} multi-KO reactions -> {args.out}")


if __name__ == "__main__":
    main()
