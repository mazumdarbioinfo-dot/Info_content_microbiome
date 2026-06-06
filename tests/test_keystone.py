"""Keystone / pathway analysis tests on a synthetic community (no network).

Run:  python tests/test_keystone.py
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from info_net.network import KoMaps
from info_net.keystone import CommunityAnalyzer


class FakeClient:
    """Minimal stand-in: only organism_kos is needed when maps are passed in."""
    def __init__(self, ko_sets):
        self._ks = ko_sets
    def organism_kos(self, org):
        return set(self._ks[org])


# Synthetic universe -------------------------------------------------------
# reactions wire KOs into a connected core (K1..K6) plus a detached pair K7,K8
MAPS = KoMaps(
    reaction={
        "K1": {"R1"}, "K2": {"R1"}, "K3": {"R1", "R2"},
        "K4": {"R2"}, "K5": {"R2", "R3"}, "K6": {"R3"},
        "K7": {"R4"}, "K8": {"R4"},
    },
    pathway={
        "K1": {"00010"}, "K2": {"00010"}, "K3": {"00010"}, "K4": {"00010"},
        "K5": {"00010"}, "K6": {"00020"}, "K7": {"00030"}, "K8": {"00030"},
    },
    enzyme={},
)
KO_SETS = {
    "X": {"K1", "K2", "K3", "K4", "K5"},   # integrated core, many unique (K1,K2,K4)
    "Y": {"K3", "K5", "K6"},               # shares K3,K5; unique K6
    "Z": {"K7", "K8"},                     # detached pair
}


def _analyzer():
    return CommunityAnalyzer(FakeClient(KO_SETS), ["X", "Y", "Z"], maps=MAPS,
                             relations=("reaction",))


def test_community_assembly():
    ca = _analyzer()
    assert ca.community_kos == {f"K{i}" for i in range(1, 9)}
    assert ca.ic_full == ca.ic_full  # finite (not NaN)


def test_keystone_ranking_shape_and_order():
    ca = _analyzer()
    ks = ca.rank_keystones(as_dataframe=False)
    assert {r.organism for r in ks} == {"X", "Y", "Z"}
    # sorted by |delta| descending
    assert all(ks[i].abs_delta >= ks[i + 1].abs_delta for i in range(len(ks) - 1))
    # X has the most integrated unique content -> top keystone
    assert ks[0].organism == "X"
    # unique-KO accounting: X uniquely owns K1,K2,K4 (K3,K5 shared with Y)
    xk = next(r for r in ks if r.organism == "X")
    assert xk.n_unique_kos == 3


def test_keystone_determinism():
    a = {r.organism: round(r.delta, 8)
         for r in _analyzer().rank_keystones(as_dataframe=False)}
    b = {r.organism: round(r.delta, 8)
         for r in _analyzer().rank_keystones(as_dataframe=False)}
    assert a == b


def test_pathway_ranking():
    ca = _analyzer()
    pw = ca.rank_pathways(min_kos=1, as_dataframe=False)
    ids = [p.pathway for p in pw]
    assert "00010" in ids
    assert all(pw[i].abs_delta >= pw[i + 1].abs_delta for i in range(len(pw) - 1))
    # the 5-KO core pathway should outrank the detached 2-KO pathway
    d = {p.pathway: p.abs_delta for p in pw}
    assert d["00010"] >= d.get("00030", 0)


def test_pathway_requires_map():
    ca = CommunityAnalyzer(FakeClient(KO_SETS), ["X", "Y"],
                           maps=KoMaps(reaction=MAPS.reaction, pathway={}, enzyme={}))
    try:
        ca.rank_pathways()
        assert False, "expected ValueError without a pathway map"
    except ValueError:
        pass


def test_pathway_org_contributions():
    ca = _analyzer()
    rows = ca.pathway_organism_contributions(top_pathways=5, min_kos=1,
                                             as_dataframe=False)
    assert rows
    # for pathway 00010, organism X should be among the contributors
    p10 = [r for r in rows if r.pathway == "00010"]
    assert any(r.organism == "X" for r in p10)


if __name__ == "__main__":
    fns = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    failed = 0
    for fn in fns:
        try:
            fn(); print(f"PASS  {fn.__name__}")
        except AssertionError as e:
            failed += 1; print(f"FAIL  {fn.__name__}: {e}")
    print(f"\n{len(fns)-failed}/{len(fns)} passed")
    sys.exit(1 if failed else 0)
