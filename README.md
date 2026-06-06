# Network Information Content for KEGG Organism Networks

Compute the **information content** of organism metabolic networks built from
KEGG, combine two organisms, and screen pairs for potential **synergistic
interaction** (e.g. metabolic complementarity / cross-feeding).

## Background & citation

This project builds on the concepts introduced in:

> Mazumdar V, Amar S, Segrè D (2013). **Metabolic Proximity in the Order of
> Colonization of a Microbial Community.** *PLoS ONE* 8(10): e77617.
> https://doi.org/10.1371/journal.pone.0077617

That paper analyses a well-characterised **dental biofilm** (the Kolenbrander
colonization model) through the lens of metabolism, and several of its ideas are
the direct ancestors of the tools here:

- **Metabolic distance between organisms** — the Jaccard distance over enzyme
  (EC) content. Here this reappears as KO/EC/reaction set overlap
  (`network.overlap_stats`, and the distance terms underlying `synergy`).
- **An information-theoretic view of a community's metabolic repertoire** — the
  paper's *added-information* metric quantifies, in Shannon nats, how much new
  enzymatic information each organism contributes to the community super-set.
  This package generalises that intuition to network structure: the
  **information content** below is the entropy of a network's eigenvector-centrality
  distribution, and the **keystone** analysis measures the change in that
  information content when an organism's unique functions are removed.
- **Synergy from conjoining metabolic networks** — the paper shows, via
  elementary flux modes, that two networks gain the most joint metabolic
  versatility at an *intermediate* metabolic distance (neither redundant nor
  incompatible). The `synergy` module captures the same non-additivity idea with
  a fast network/closed-form surrogate instead of flux-mode enumeration.
- **The dental biofilm model system** — the case study in `demo_dental/` and the
  interactive explorer use the same oral-colonization consortium, and the
  observation that the late colonizer *P. gingivalis* is metabolically peripheral
  (asaccharolytic, heme-scavenging) is consistent with that paper's layer
  analysis. See the dental section below for how this plays out in the keystone
  ranking.

If you use this code, please cite the paper above (see `CITATION.cff` for a
machine-readable entry, and the BibTeX at the end of this file).

## The metric

Information content is the normalised entropy of the eigenvector-centrality
distribution:

1. Eigenvector centrality `c = (c_1 … c_n)` over the nodes.
2. Probability distribution `p_i = c_i / Σ_j c_j`.
3. Shannon entropy `H(p) = − Σ_i p_i log p_i`.
4. Maximum entropy is the uniform case `H_max = log n` (`p_i = 1/n`).
5. **`IC = H(p) / H_max ∈ [0, 1]`.**

`IC = 1` means centrality is perfectly even across all nodes (homogeneous
structure such as a cycle or complete graph); `IC → 0` means centrality is
concentrated on a few hubs (hierarchical structure such as a star). `IC` is
independent of the log base.

Validated against graphs with known structure (`tests/test_infocontent.py`):
cycles and complete graphs give exactly `1.0`, a star gives the analytic
closed-form value, and `star < path < cycle`.

## How an organism becomes a network

Node identity must be organism-independent for "A + B" to mean anything, so
nodes are universal KEGG ids, never organism-specific gene ids. Two
representations are provided:

| `node_type`  | nodes | edge rule |
|--------------|-------|-----------|
| `metabolite` (default) | compounds `Cxxxxx` | substrate — product of each reaction the organism encodes |
| `reaction`   | reactions `rn:Rxxxxx` | two reactions sharing a (non-currency) compound |
| `ko`         | KOs + reactions + pathways + EC numbers | KO—Reaction, KO—Pathway, KO—EC mappings (see below) |

### KO functional graph (`node_type="ko"`)

A heterogeneous graph built directly from the three KEGG mappings you asked for:

```
KO ──(KO-Reaction)── rn:Rxxxxx
KO ──(KO-Pathway)─── path:00010
KO ──(KO-EC)──────── ec:1.1.1.1
```

Every node carries an `ntype` in `{ko, reaction, pathway, ec}`. An organism is
its KO repertoire (`link/ko/<org>`), and the graph is the KOs plus the
reaction/pathway/EC entities they map to. Because all four id types are
organism-independent, two organisms' KO graphs **merge cleanly** under
`combine` (shared KOs/reactions/pathways/EC fuse, and A-only and B-only KOs
become connected wherever they share a reaction, pathway or EC) — so it drops
straight into the same synergy pipeline. Pick which mappings to use with
`relations=("reaction","pathway","ec")` (CLI `--relations`).

Data sources and one wrinkle worth knowing: KO→EC and KO→Pathway come from the
bulk `link/enzyme/ko` and `link/pathway/ko` endpoints (pathway ids are
collapsed to a canonical 5-digit number so `map00010`/`ko00010` count as one).
KO→Reaction **cannot** use the bulk `link/reaction/ko` endpoint — it returns
reaction *classes* (`rc:`), not reactions — so the true KO→`rn:` map is
reconstructed once by parsing the KO reference-pathway KGMLs and cached to
`.cache/ko_reaction_map.json`. The first `ko` run therefore spends ~2 min
building that map; afterwards it is instant.

A **KO–KO projection** (`build_ko_projection`) is also provided: nodes are KOs,
linked when they share a reaction/pathway/EC, edge weight summing shared-target
counts scaled by per-relation weights (pathway co-membership is down-weighted
by default, since pathways are broad and create dense cliques; overview/global
maps are excluded). The projection does **not** compose under union, so for
cross-organism synergy build it on the combined KO set with
`combined_ko_projection(ko_A, ko_B, maps)`.

An organism's network is the union of these edges across all its KEGG pathway
KGML files. **Currency metabolites** (H₂O, ATP, NAD(P)(H), CO₂, Pi, CoA, …) are
removed by default for metabolite graphs because, left in, those hubs touch
nearly every reaction and dominate the centrality vector. The set is
`info_net.DEFAULT_CURRENCY` — edit it or pass `currency=set()` to keep all.

## Combining organisms and detecting synergy

`combine(A, B)` is a graph union: shared compounds/reactions merge, and emergent
cross-organism connectivity appears wherever A-only and B-only nodes are
bridged by a shared metabolite. The pipeline reports:

* `IC_A`, `IC_B` — each organism alone
* `IC_AB` — the combined (union) network
* `IC_disjoint` — a **no-interaction null**: each organism keeps its own
  internal centrality distribution and the two merely coexist. Computed by the
  closed form `H_dis = w_A·H_A + w_B·H_B + H(w_A,w_B)` with `w_A = n_A/(n_A+n_B)`
  (this avoids the degeneracy of running eigenvector centrality on a literally
  disconnected graph, where the dominant eigenvector collapses onto one side).

and four non-additivity scores:

| score | definition | reads as |
|-------|------------|----------|
| `delta_vs_disjoint` *(primary)* | `IC_AB − IC_disjoint` | effect of letting the two share a metabolite vocabulary, repertoires held fixed |
| `delta_vs_wmean` | `IC_AB − (n_A·IC_A+n_B·IC_B)/(n_A+n_B)` | vs size-weighted average of the parts |
| `delta_vs_mean` | `IC_AB − mean(IC_A,IC_B)` | vs plain average |
| `delta_vs_max`  | `IC_AB − max(IC_A,IC_B)` | vs the more even of the two |

**Interpret these as hypothesis-generating structural signals, not proven
biological synergy.** A non-zero score flags a pair whose combined network is
structurally *more (or less) than the sum of its parts*; the sign should be
read together with the overlap statistics, and promising pairs validated with
mechanistic methods (flux modelling, the synbiotic-design skills, lab data).

## Usage

```bash
pip install -r requirements.txt
```

CLI:

```bash
# one pair, full metabolite networks
python scripts/run_pair.py buc eco

# faster demo: cap pathways per organism
python scripts/run_pair.py buc eco --max-pathways 40

# reaction-node graph instead of metabolite
python scripts/run_pair.py buc eco --node-type reaction

# KO functional graph using all three mappings (first run builds the
# KO->reaction map, ~2 min, then cached)
python scripts/run_pair.py buc eco --node-type ko

# KO graph from reaction + EC mappings only (drops the broad pathway hubs)
python scripts/run_pair.py buc eco --node-type ko --relations reaction,ec

# rank every pair among several organisms, write CSV
python scripts/run_pair.py buc eco bsu lpl --metric delta_vs_disjoint --csv pairs.csv

# build a large pairwise interaction matrix (resumable; one row per pair).
# Live API:
python scripts/interaction_matrix.py --n-random 100 --seed 42 --node-type ko \
       --out data/interaction_100.csv
# Same, but from the local KG-project exports (KO graph):
python scripts/interaction_matrix.py --local /path/to/exports --n-random 100 \
       --seed 42 --out data/interaction_100.csv
```

Library:

```python
from info_net import KeggClient, analyze_pair, rank_pairs, organism_graph, information_content

kc = KeggClient()                       # results cached under .cache/
res = analyze_pair(kc, "buc", "eco")    # SynergyResult
print(res.as_dict())

# information content of a single organism graph
G = organism_graph(kc, "eco", node_type="metabolite")
print(information_content(G).information_content)

# screen many organisms
ranked = rank_pairs(kc, ["buc", "eco", "bsu"], metric="delta_vs_disjoint")
```

Any networkx graph works directly, independent of KEGG:

```python
import networkx as nx
from info_net import information_content, analyze_graph_pair
information_content(nx.karate_club_graph()).information_content
```

## Offline data + the demo notebook

`LocalKeggData` is a drop-in replacement for `KeggClient` that reads the
knowledge-graph project's local exports instead of the KEGG API, so the same
`organism_graph` / synergy code runs offline:

```python
from info_net import LocalKeggData, KoMaps, build_ko_graph, information_content
ld = LocalKeggData("ko_reaction.tsv", "kegg_org_gene_ko_tsv.gz", cache_dir=".cache")
maps = KoMaps(reaction=ld.ko_reaction_map(), pathway={}, enzyme={})
G = build_ko_graph(ld.organism_kos("eco"), maps, relations=("reaction",))
print(information_content(G).information_content)
```

It expects two tab-separated files: `ko_reaction.tsv` (`ko:K00001  rn:R00623`)
and an org→gene→KO export (`eco  eco:b0001  K08278`, `.tsv` or `.gz`). The
local KO→reaction file already carries true `rn:` ids, so it sidesteps the
broken bulk endpoint described above. Pathway/EC relations are not in this
export — use the live `KeggClient` if you want them.

`notebooks/kegg_synergy_demo.ipynb` (with `kegg_synergy_demo.html` as a rendered
preview) walks through the whole thing on **100 random KEGG organisms** from the
local export: per-organism IC, all 4 950 pairwise synergy scores, a hierarchically
clustered synergy heatmap, overlap/`IC_AB` heatmaps, and a synergy-vs-overlap
scatter. Point `DATA_DIR` (or the `KEGG_DATA_DIR` env var) at your export folder.

## Keystone organisms & pathway IC deltas

Given a *collection* of organisms, `CommunityAnalyzer` builds the community KO
network (the union of every member's KO repertoire) and ranks ablations by how
much they change its information content:

```python
from info_net import KeggClient, CommunityAnalyzer, fetch_pathway_names
ca = CommunityAnalyzer(KeggClient(), ["eco", "bsu", "buc", "lpl", "syn"],
                       pathway_names=fetch_pathway_names())
ca.rank_keystones()                       # organisms ranked by |delta IC|
ca.rank_pathways()                        # pathways ranked by |delta IC|
ca.pathway_organism_contributions(top_pathways=20)   # per-organism breakdown
ca.contribution_matrix(top_pathways=20)   # pathway x organism delta matrix
```

* **Keystone ranking** — leave-one-out per organism: remove the KOs an organism
  *uniquely* contributes (those no other member encodes) and recompute IC.
  `delta_i = IC(community) − IC(community∖i)`. Largest |delta| = keystone. This
  rewards organisms whose distinctive genes are *wired into* the shared core,
  not merely numerous — e.g. for `eco bsu buc lpl syn`, *B. subtilis* and
  *E. coli* dominate while the endosymbiont *Buchnera* scores ≈ 0.
* **Pathway ranking** — ablate each KEGG pathway's community KOs and recompute
  IC. `delta_p = IC(community) − IC(community without pathway-p KOs)`.
* **Per-organism pathway contribution** — for the top pathways, remove the KOs
  in pathway *p* unique to organism *i*: how much each organism's exclusive
  contribution drives that pathway's IC delta (rendered as a heatmap by the CLI).

CLI:

```bash
python scripts/keystone.py eco bsu buc lpl syn --names \
       --out-prefix out/community --heatmap out/contrib.png
python scripts/keystone.py --orgs-file community.txt --out-prefix out/run   # from a file
python scripts/keystone.py --local /data/exports eco bsu buc \
       --ko-pathway /data/exports/ko_pathway.tsv --out-prefix out/run        # offline
```

Two design points worth knowing:

* **Whole-graph IC is the default here** (unlike the synergy pipeline, which
  uses the largest component). Ablation rankings need *graded* deltas;
  restricting to the largest connected component turns IC into a step function
  (it barely moves until a removal flips which component is largest), collapsing
  the ranking into ties and zeros. Pass `--largest-component` to override.
* **Determinism.** Centrality is computed from a sorted adjacency with a fixed
  ARPACK start vector, so results are reproducible across processes even when
  the leading spectral gap is small (otherwise the random start drifts).
  Eigenvector centrality is inherently sensitive when that gap is tiny — the
  numbers are stable, but treat near-ties in the ranking as near-ties.
* Keystone ranking needs only KO→reaction (works on the local export); the
  pathway features need a KO→pathway map (live `KeggClient`, a `--ko-pathway`
  file for `--local`, or `maps=`). Example outputs are in `demo_community/`.

## Dental biofilm case study & interactive explorer

The keystone/pathway tools were run on a 12-species model subgingival plaque
consortium spanning the ecological succession — early colonizers
(*S. gordonii* `sgo`, *S. sanguinis* `ssa`, *S. oralis* `sor`,
*A. oris* `aos`), acidogenic *S. mutans* `smu`, the lactate-bridging
*V. parvula* `vpr`, the bridge organism *F. nucleatum* `fnu`, and the
orange/red-complex periodontal pathogens *P. intermedia* `pit`,
*A. actinomycetemcomitans* `aat`, *P. gingivalis* `pgi`,
*T. forsythia* `tfo`, *T. denticola* `tde`.

IC keystone ranking (whole 12-species community, reaction projection):

| rank | organism | ΔIC | rank | organism | ΔIC |
|------|----------|----:|------|----------|----:|
| 1 | *S. oralis* | +0.0204 | 7 | *T. forsythia* | −0.0007 |
| 2 | *A. actinomycetemcomitans* | +0.0165 | 8 | *F. nucleatum* | −0.0006 |
| 3 | *S. gordonii* | +0.0128 | 9 | *S. mutans* | −0.0005 |
| 4 | *A. oris* | −0.0023 | 10 | *P. gingivalis* | −0.0003 |
| 5 | *T. denticola* | −0.0014 | 11 | *P. intermedia* | −0.0003 |
| 6 | *V. parvula* | −0.0010 | 12 | *S. sanguinis* | −0.0002 |

The metabolic-information keystones are the early-colonizer streptococci and
*Aggregatibacter* — metabolically versatile foundational species whose distinctive
enzymatic content most shapes the community's functional network. Top pathways by
IC delta are nucleotide metabolism (purine, pyrimidine, nicotinate), followed by
biofilm-relevant ABC transporters, two-component systems and quorum sensing.

**A deliberate caveat.** *P. gingivalis* is widely described as a "keystone
pathogen" of periodontitis — a low-abundance organism that remodels the host
response and the surrounding community. It ranks near the **bottom** here, and
that is the correct, honest result: this metric measures *metabolic-network*
centrality, and *P. gingivalis* is asaccharolytic with a specialized, peripheral
metabolism. The clinical keystone role is immunological, not metabolic — a
different sense of "keystone" than this tool captures. This is consistent with
Mazumdar et al. (2013), which places *P. gingivalis* in the outermost biofilm
layer and notes its reliance on heme/porphyrin scavenging rather than central
carbon metabolism. Use the IC keystone as a hypothesis about metabolic-functional
influence, not as a proxy for pathogenicity. Outputs are in `demo_dental/`.

### Interactive explorer (front end)

`frontend/dental_biofilm_explorer.html` is a self-contained page (open it in any
browser; no external dependencies beyond the web fonts). It lets you **add or
remove species on the fly** — via per-species toggles or successional presets
(pioneers → bridges → full plaque). As the community changes, the **community
information content** and the **keystone ranking** recompute live in the browser,
alongside live metrics (total KOs, KOs in the connected core, reaction links, and
KOs shared by ≥2 species). The in-browser IC/keystone math is a power-iteration
port of the Python pipeline and matches it exactly (IC = 0.2752, top keystone
*S. oralis*, for all 12 species).

Rebuild it for any community:

```bash
python scripts/export_network.py <org codes> --meta frontend/dental_meta.json \
       --out demo_dental/dental_network.json     # or --local DATA_DIR
python frontend/build.py                          # -> dental_biofilm_explorer.html
```

## Top synergistic pairs & literature co-occurrence (100-organism demo)

The 10 highest-synergy pairs from `demo_100org_ko_synergy.csv` (full table with
notes in `demo_100org_top10_literature.csv`). KEGG codes were mapped to species
names via `rest.kegg.jp/list/organism`, and each distinct pairing was checked
for literature co-occurrence by web search.

| # | pair | species | synergy | Jaccard | literature co-occurrence |
|---|------|---------|--------:|--------:|--------------------------|
| 1–6 | *Nocardia* × *Salmonella enterica* | *N. yunnanensis* / *N. gipuzkoensis* × *S. enterica* (Typhimurium / Heidelberg / Agona) | 0.1444 | ~0.34 | **Yes (genus-level)** — opportunistic clinical co-infection |
| 7–8 | *Allochromatium tepidum* × *Nocardia* | *A. tepidum* × *N. gipuzkoensis* / *N. yunnanensis* | 0.1431 | ~0.36 | **No** — disjoint niches |
| 9–10 | *Francisella tularensis* × *Nocardia* | *F. tularensis* SCHU S4 × *N. yunnanensis* / *N. gipuzkoensis* | 0.1410 | ~0.33 | **No** — none found |

What the top 10 actually are: three distinct species-level pairings multiplied
by near-duplicate congeners/serovars (two *Nocardia* spp. × three *Salmonella*
serovars = 6 identical-scoring pairs, etc.). The repeated scores are a useful
consistency check — functionally near-identical genomes get near-identical
synergy — and a reminder to deduplicate at species level before reading a
ranking.

Literature findings:

* **_Nocardia_ × _Salmonella enterica_** — the only pairing with documented
  co-occurrence. A 2025 *BMC Pulmonary Medicine* case report describes a
  polymicrobial pulmonary infection involving *Nocardia* and *Salmonella
  enterica* in an immunocompromised patient, and *Nocardia* opportunistic
  co-infections are reported more broadly (e.g. with *Brucella*, *Aspergillus*,
  *Mycobacterium avium* complex). This is clinical co-infection in a
  compromised host, **not** evidence of metabolic cooperation. The specific
  top-ranked species (*N. yunnanensis*, *N. gipuzkoensis*) are recently
  described environmental isolates with essentially no co-occurrence literature
  of their own.
* **_Allochromatium tepidum_ × _Nocardia_** — no co-occurrence. *A. tepidum* is
  a mildly thermophilic anaerobic purple-sulfur phototroph from hot springs;
  *Nocardia* is an aerobic soil actinomycete / opportunistic pathogen. Their
  niches do not overlap.
* **_Francisella tularensis_ × _Nocardia_** — no co-infection or shared-niche
  literature found; both merely appear in overlapping differential-diagnosis
  lists.

Takeaway: the high-synergy pairs are driven by **functional-repertoire
complementarity** (recall synergy here is essentially uncorrelated with raw
overlap, Pearson r ≈ −0.08), pairing a metabolically versatile, large-genome
actinomycete (*Nocardia*) with smaller-genome specialists. That complementarity
mostly does **not** correspond to any documented ecological co-occurrence —
exactly the behaviour the caveats predict. The metric proposes *candidate*
metabolic complementarity for downstream validation; it does not assert that the
organisms are found, or cooperate, together.

## Layout

```
info_net/
  infocontent.py   eigenvector centrality (robust, spectral) + normalised entropy
  kegg_client.py   KEGG REST client: cache, rate limiting, KO mappings
  network.py       KGML + KO graph builders, projection, combine/overlap
  synergy.py       IC of A, B, union, null baseline + non-additivity scores + ranking
  keystone.py      CommunityAnalyzer: keystone + pathway IC-delta ranking, per-org contribution
  local_data.py    offline drop-in for KeggClient (reads KG-project TSV exports)
scripts/run_pair.py            CLI: IC + synergy for a pair / rank all pairs
scripts/interaction_matrix.py  CLI: resumable pairwise synergy matrix
scripts/keystone.py            CLI: keystone + pathway ranking + per-org heatmap
scripts/export_network.py      CLI: export a community's KO network as JSON for the explorer
tests/                         math validation, KO builder, keystone tests
notebooks/                     executed 100-organism synergy demo (+ HTML)
demo_community/                example keystone/pathway outputs + heatmap
demo_dental/                   dental biofilm outputs + network JSON for the explorer
frontend/                      interactive explorer (dental_biofilm_explorer.html + source)
```

## Modelling choices and caveats

* **Eigenvector centrality is a single-dominant-component construct.** By
  default centrality is computed on the largest connected component
  (`on_largest_component=True`); pass `--whole-graph` to use the full
  adjacency leading eigenvector instead (isolated structure then lowers IC).
* **Representation matters.** Metabolite and reaction graphs can disagree on
  the sign of synergy for the same pair — they measure different structure.
  Report which you used.
* **Currency filtering matters.** It strongly affects metabolite-graph
  centrality; the default list is deliberately conservative and editable.
* **KO pathway nodes are hubs.** In the `ko` graph, pathway nodes connect to
  many KOs and (like currency metabolites) pull centrality toward themselves;
  giant overview maps are excluded by default, and `--relations reaction,ec`
  drops pathway edges entirely if you want a purely reaction/enzyme view.
* **KGML coverage.** Only reactions present in an organism's KGML pathway maps
  are included; pathways without KGML (many signalling/regulatory maps)
  contribute nothing.
* Graphs are treated as **undirected** and edge weights default to reaction
  multiplicity (`--no-weight` to ignore).
```

## References & citation

This work builds on:

Mazumdar V, Amar S, Segrè D (2013). *Metabolic Proximity in the Order of
Colonization of a Microbial Community.* PLoS ONE 8(10): e77617.
https://doi.org/10.1371/journal.pone.0077617

```bibtex
@article{Mazumdar2013MetabolicProximity,
  title   = {Metabolic Proximity in the Order of Colonization of a Microbial Community},
  author  = {Mazumdar, Varun and Amar, Salomon and Segr{\`e}, Daniel},
  journal = {PLOS ONE},
  volume  = {8},
  number  = {10},
  pages   = {e77617},
  year    = {2013},
  doi     = {10.1371/journal.pone.0077617},
  url     = {https://doi.org/10.1371/journal.pone.0077617},
  publisher = {Public Library of Science}
}
```
