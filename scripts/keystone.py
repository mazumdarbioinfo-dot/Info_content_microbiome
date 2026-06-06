#!/usr/bin/env python3
"""
Keystone & pathway information-content analysis for a community of organisms.

Given a set of KEGG organism codes, ranks (a) organisms by the change in network
information content their unique gene content causes (keystone species), and
(b) KEGG pathways by their IC delta, with a per-organism contribution breakdown.

Examples
--------
  # live KEGG (keystone + pathways + per-organism contributions + heatmap)
  python scripts/keystone.py eco bsu buc lpl syn \
         --names --out-prefix out/community --heatmap out/contrib.png

  # from a file of organism codes (one per line)
  python scripts/keystone.py --orgs-file community.txt --out-prefix out/run

  # local KG-project exports (keystone needs only KO-Reaction; pathway features
  # need a KO-Pathway file too)
  python scripts/keystone.py --local /data/exports eco bsu buc \
         --ko-pathway /data/exports/ko_pathway.tsv --out-prefix out/run
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import pandas as pd

from info_net import KeggClient, CommunityAnalyzer, fetch_pathway_names
from info_net.local_data import LocalKeggData


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("organisms", nargs="*", help="KEGG organism codes")
    ap.add_argument("--orgs-file", help="file with one organism code per line")
    ap.add_argument("--relations", default="reaction",
                    help="comma list from reaction,pathway,ec for the IC graph")
    ap.add_argument("--local", metavar="DATA_DIR",
                    help="use local exports (ko_reaction.tsv + kegg_org_gene_ko_tsv.gz)")
    ap.add_argument("--ko-pathway", help="KO->pathway TSV (enables pathway features "
                                         "with --local)")
    ap.add_argument("--ko-enzyme", help="KO->EC TSV (optional, for --relations ec)")
    ap.add_argument("--top-pathways", type=int, default=20,
                    help="pathways to break down by organism (and to plot)")
    ap.add_argument("--min-pathway-kos", type=int, default=3,
                    help="ignore pathways with fewer community KOs than this")
    ap.add_argument("--graph-mode", choices=["projection", "hetero"],
                    default="projection",
                    help="projection: KO-KO graph (smooth ablation; default); "
                         "hetero: bipartite KO-Reaction/Pathway/EC graph")
    ap.add_argument("--largest-component", action="store_true",
                    help="restrict IC to the largest connected component "
                         "(default: whole graph; LCC makes ablation deltas a "
                         "coarse step function — usually not what you want here)")
    ap.add_argument("--names", action="store_true",
                    help="fetch pathway names from KEGG (one call; cosmetic)")
    ap.add_argument("--out-prefix", default="community",
                    help="write <prefix>_keystones.csv / _pathways.csv / "
                         "_pathway_org.csv")
    ap.add_argument("--heatmap", default=None,
                    help="write a pathway x organism contribution heatmap PNG")
    args = ap.parse_args()

    orgs = list(args.organisms)
    if args.orgs_file:
        with open(args.orgs_file) as f:
            orgs += [ln.strip() for ln in f if ln.strip() and not ln.startswith("#")]
    if len(orgs) < 2:
        ap.error("provide at least 2 organism codes (positional or --orgs-file)")

    if args.local:
        client = LocalKeggData(
            os.path.join(args.local, "ko_reaction.tsv"),
            os.path.join(args.local, "kegg_org_gene_ko_tsv.gz"),
            cache_dir=(os.path.join(args.local, ".cache")
                       if os.access(args.local, os.W_OK) else os.path.abspath(".cache")),
            ko_pathway_tsv=args.ko_pathway, ko_enzyme_tsv=args.ko_enzyme)
    else:
        client = KeggClient()

    names = fetch_pathway_names() if args.names else None
    relations = tuple(r.strip() for r in args.relations.split(",") if r.strip())

    print(f"community: {len(orgs)} organisms; relations={relations}")
    ca = CommunityAnalyzer(client, orgs, relations=relations,
                           on_largest_component=args.largest_component,
                           graph_mode=args.graph_mode, pathway_names=names)
    print(f"community KO network: {len(ca.community_kos):,} KOs; "
          f"IC_full = {ca.ic_full:.4f}\n")

    os.makedirs(os.path.dirname(args.out_prefix) or ".", exist_ok=True)

    # --- keystones ---
    ks = ca.rank_keystones()
    ks.to_csv(f"{args.out_prefix}_keystones.csv", index=False)
    print("=== keystone ranking (by |delta IC|) ===")
    print(ks.head(10).round(4).to_string(index=False))

    # --- pathways (optional; needs a KO->pathway map) ---
    has_pathways = bool(ca.maps.pathway)
    if not has_pathways:
        print("\n[pathway analysis skipped: no KO->pathway map. Use live KeggClient "
              "or pass --ko-pathway with --local.]")
    else:
        pw = ca.rank_pathways(min_kos=args.min_pathway_kos)
        pw.to_csv(f"{args.out_prefix}_pathways.csv", index=False)
        print("\n=== pathway ranking (by |delta IC|) ===")
        cols = ["pathway", "name", "n_kos", "delta", "abs_delta"]
        print(pw[cols].head(10).round(4).to_string(index=False))

        contrib = ca.pathway_organism_contributions(
            top_pathways=args.top_pathways, min_kos=args.min_pathway_kos)
        contrib.to_csv(f"{args.out_prefix}_pathway_org.csv", index=False)
        print(f"\n=== per-organism pathway contributions "
              f"(top {args.top_pathways} pathways) ===")
        print(contrib.sort_values("abs_delta", ascending=False)
              .head(12)[["pathway", "name", "organism", "n_kos", "n_unique_kos",
                         "delta"]].round(4).to_string(index=False))

        if args.heatmap:
            _heatmap(ca, args.top_pathways, args.min_pathway_kos, args.heatmap)
            print(f"\nwrote heatmap {args.heatmap}")

    print(f"\nwrote {args.out_prefix}_keystones.csv"
          + (f", {args.out_prefix}_pathways.csv, {args.out_prefix}_pathway_org.csv"
             if has_pathways else ""))


def _heatmap(ca, top_pathways, min_kos, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import seaborn as sns
    M = ca.contribution_matrix(top_pathways=top_pathways, min_kos=min_kos)
    if M.empty:
        return
    plt.figure(figsize=(max(6, 0.5 * M.shape[1] + 4), max(5, 0.4 * M.shape[0] + 2)))
    sns.heatmap(M, cmap="RdBu_r", center=0,
                cbar_kws={"label": "contribution to pathway IC (delta)"})
    plt.title("Per-organism contribution to pathway information content")
    plt.xlabel("organism"); plt.ylabel("pathway")
    plt.tight_layout()
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    plt.savefig(path, dpi=130)
    plt.close()


if __name__ == "__main__":
    main()
