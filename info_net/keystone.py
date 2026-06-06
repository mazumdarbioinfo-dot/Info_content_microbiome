"""
Community analysis: keystone organisms and pathway information-content deltas.

Given a collection of organisms, build the **community** KO network (the union
of every organism's KO repertoire) and measure how its information content
changes under ablations:

* **Keystone ranking** — leave-one-out (LOO) per organism. For organism *i*,
  remove the KOs it *uniquely* contributes (those no other community member
  encodes) and recompute IC. `delta_i = IC(community) − IC(community∖i)`.
  The organisms with the largest |delta| are keystones: their distinctive gene
  content most reshapes the network's information content.

* **Pathway ranking** — for each KEGG pathway present in the community, remove
  the community KOs assigned to that pathway and recompute IC.
  `delta_p = IC(community) − IC(community without pathway-p KOs)`.

* **Per-organism pathway contribution** — for the top pathways, decompose the
  effect by organism: for (pathway *p*, organism *i*) remove the KOs in *p* that
  are unique to *i* and recompute IC. This says how much each organism's
  exclusive contribution to a pathway drives that pathway's IC delta.

`delta` is signed (positive ⇒ the ablated element was making the network more
even / better integrated; negative ⇒ it was concentrating centrality). Rankings
are by |delta|. IC is non-linear, so per-organism deltas do not sum to a
pathway's total delta — read them as individual marginal effects.

Notes
-----
* Keystone ranking needs only KO→reaction (works on the local export).
* Pathway features need a KO→pathway map: use `KeggClient` (its
  `ko_pathway_map()`), supply one to `LocalKeggData`, or pass `maps=` directly.
* Giant overview/global maps are excluded from pathway analysis by default.

Builds on the community metabolic-information framework of Mazumdar, Amar &
Segre (2013), PLoS ONE 8(10):e77617 (doi:10.1371/journal.pone.0077617); the
dental biofilm case study uses the oral-colonization model analysed there.
"""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, asdict
from typing import Dict, List, Optional, Sequence, Set

import numpy as np

from .infocontent import information_content
from .network import (build_ko_graph, build_ko_projection, KoMaps,
                      DEFAULT_PATHWAY_EXCLUDE, DEFAULT_RELATION_WEIGHTS)


@dataclass
class KeystoneScore:
    organism: str
    n_kos: int           # KOs this organism contributes to the community
    n_unique_kos: int    # KOs only this organism contributes
    ic_full: float
    ic_removed: float
    delta: float         # ic_full - ic_removed (signed)
    abs_delta: float


@dataclass
class PathwayScore:
    pathway: str         # canonical 5-digit id, e.g. '00010'
    name: str
    n_kos: int           # community KOs assigned to this pathway
    ic_full: float
    ic_removed: float
    delta: float
    abs_delta: float


@dataclass
class PathwayOrgContribution:
    pathway: str
    name: str
    organism: str
    n_kos: int           # this organism's KOs in the pathway (in community)
    n_unique_kos: int    # of those, the ones unique to this organism
    delta: float         # ic_full - IC(community without org's unique pathway-p KOs)
    abs_delta: float


def _as_df(rows):
    import pandas as pd
    return pd.DataFrame([asdict(r) for r in rows])


class CommunityAnalyzer:
    def __init__(
        self,
        client,
        organisms: Sequence[str],
        relations=("reaction",),
        maps: Optional[KoMaps] = None,
        on_largest_component: bool = False,
        pathway_exclude: Optional[Set[str]] = None,
        pathway_names: Optional[Dict[str, str]] = None,
        graph_mode: str = "projection",
        relation_weights: Optional[Dict[str, float]] = None,
    ):
        """graph_mode:
          'projection' (default) — KO-KO graph (KOs linked when they share a
             reaction/pathway/EC). The right choice for keystone / pathway deltas.
          'hetero' — bipartite KO-Reaction/Pathway/EC graph (parity with synergy).

        on_largest_component (default False = whole graph): ablation rankings need
        graded deltas. Restricting to the largest connected component makes IC a
        *step function* under ablation (it barely moves until a removal flips which
        component is largest), collapsing the ranking to ties and zeros. Whole-graph
        IC instead changes smoothly as KOs are removed. Set True only if you
        specifically want core-only centrality and accept the coarse ranking."""
        self.client = client
        self.organisms = list(dict.fromkeys(organisms))   # dedupe, keep order
        self.relations = tuple(relations)
        self.maps = maps or KoMaps.load(client)
        self.lcc = on_largest_component
        self.graph_mode = graph_mode
        self.relation_weights = relation_weights or DEFAULT_RELATION_WEIGHTS
        self.pathway_exclude = (DEFAULT_PATHWAY_EXCLUDE if pathway_exclude is None
                                else set(pathway_exclude))
        self.pathway_names = pathway_names or {}

        self.ko_sets: Dict[str, Set[str]] = {
            o: set(client.organism_kos(o)) for o in self.organisms
        }
        self.ko_count: Counter = Counter()
        for s in self.ko_sets.values():
            self.ko_count.update(s)
        self.community_kos: Set[str] = set(self.ko_count)
        self._ic_full: Optional[float] = None

    # ---- core -------------------------------------------------------------
    def _ic(self, ko_subset: Set[str]) -> float:
        if len(ko_subset) < 2:
            return float("nan")
        if self.graph_mode == "projection":
            G = build_ko_projection(ko_subset, self.maps, relations=self.relations,
                                    relation_weights=self.relation_weights,
                                    pathway_exclude=self.pathway_exclude)
        else:
            G = build_ko_graph(ko_subset, self.maps, relations=self.relations,
                               pathway_exclude=self.pathway_exclude)
        return information_content(G, on_largest_component=self.lcc).information_content

    @property
    def ic_full(self) -> float:
        if self._ic_full is None:
            self._ic_full = self._ic(self.community_kos)
        return self._ic_full

    def name_for(self, pathway: str) -> str:
        return self.pathway_names.get(pathway, pathway)

    # ---- keystone ---------------------------------------------------------
    def rank_keystones(self, as_dataframe: bool = True):
        full = self.ic_full
        rows: List[KeystoneScore] = []
        for o in self.organisms:
            unique = {k for k in self.ko_sets[o] if self.ko_count[k] == 1}
            removed = self.community_kos - unique
            ic_rm = self._ic(removed)
            d = full - ic_rm
            rows.append(KeystoneScore(o, len(self.ko_sets[o]), len(unique),
                                      full, ic_rm, d, abs(d) if d == d else -1.0))
        rows.sort(key=lambda r: (r.abs_delta if r.abs_delta == r.abs_delta else -1),
                  reverse=True)
        return _as_df(rows) if as_dataframe else rows

    # ---- pathways ---------------------------------------------------------
    def _pathway_to_kos(self) -> Dict[str, Set[str]]:
        if not self.maps.pathway:
            raise ValueError(
                "No KO->pathway map available. Use KeggClient (which provides "
                "ko_pathway_map()), give LocalKeggData a ko_pathway file, or pass "
                "maps=KoMaps(..., pathway=<map>) to CommunityAnalyzer.")
        p2k: Dict[str, Set[str]] = {}
        for ko in self.community_kos:
            for p in self.maps.pathway.get(ko, ()):
                if p in self.pathway_exclude:
                    continue
                p2k.setdefault(p, set()).add(ko)
        return p2k

    def rank_pathways(self, min_kos: int = 3, as_dataframe: bool = True):
        full = self.ic_full
        p2k = self._pathway_to_kos()
        rows: List[PathwayScore] = []
        for p, kos in p2k.items():
            if len(kos) < min_kos:
                continue
            ic_rm = self._ic(self.community_kos - kos)
            d = full - ic_rm
            rows.append(PathwayScore(p, self.name_for(p), len(kos), full, ic_rm,
                                     d, abs(d) if d == d else -1.0))
        rows.sort(key=lambda r: (r.abs_delta if r.abs_delta == r.abs_delta else -1),
                  reverse=True)
        return _as_df(rows) if as_dataframe else rows

    def pathway_organism_contributions(
        self, top_pathways: int = 20, min_kos: int = 3, as_dataframe: bool = True
    ):
        full = self.ic_full
        p2k = self._pathway_to_kos()
        ranked = self.rank_pathways(min_kos=min_kos, as_dataframe=False)[:top_pathways]
        rows: List[PathwayOrgContribution] = []
        for ps in ranked:
            kos_p = p2k[ps.pathway]
            for o in self.organisms:
                org_p = kos_p & self.ko_sets[o]
                if not org_p:
                    continue
                unique = {k for k in org_p if self.ko_count[k] == 1}
                ic_rm = self._ic(self.community_kos - unique) if unique else full
                d = full - ic_rm
                rows.append(PathwayOrgContribution(
                    ps.pathway, ps.name, o, len(org_p), len(unique),
                    d, abs(d) if d == d else -1.0))
        return _as_df(rows) if as_dataframe else rows

    def contribution_matrix(self, top_pathways: int = 20, min_kos: int = 3):
        """Pathway×organism matrix of per-organism contribution deltas (pandas)."""
        import pandas as pd
        df = self.pathway_organism_contributions(top_pathways=top_pathways,
                                                 min_kos=min_kos, as_dataframe=True)
        if df.empty:
            return df
        label = df["pathway"] + (" " + df["name"]).where(df["name"] != df["pathway"], "")
        df = df.assign(label=label)
        return df.pivot_table(index="label", columns="organism", values="delta",
                              fill_value=0.0)


def fetch_pathway_names() -> Dict[str, str]:
    """{ '00010': 'Glycolysis / Gluconeogenesis', ... } via one KEGG call.
    Cosmetic labels only; safe to skip when working fully offline."""
    import requests
    out: Dict[str, str] = {}
    try:
        txt = requests.get("https://rest.kegg.jp/list/pathway", timeout=30,
                           headers={"User-Agent": "infonet/1.0"}).text
        for ln in txt.splitlines():
            parts = ln.split("\t")
            if len(parts) == 2:
                num = "".join(c for c in parts[0] if c.isdigit())
                if num:
                    out[num] = parts[1]
    except Exception:
        pass
    return out
