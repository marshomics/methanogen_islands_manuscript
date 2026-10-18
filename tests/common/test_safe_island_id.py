"""CC-16 / contract section 1: one island-id rule. Every copy of the safe-id rule in the pipeline (collect_islands,
the MGE legacy path, family_occupancy, the signature detectors) must equal mi_common.keys.safe_island_id."""
import os
import sys

import pandas as pd
import pytest

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "bin"))
sys.path.insert(0, os.path.join(REPO, "tools"))
from mi_common import keys  # noqa: E402

JUNE_IDS = sorted(set(pd.read_csv(os.path.join(REPO, "tests", "fixtures", "june", "output", "results", "island_calls.tsv"),
                                  sep="\t", dtype=str, keep_default_na=False)["island_id"]))
# internal-character cases; leading/trailing padding is covered separately (only the producer strips it)
EDGE = ["NoNick.56.HYP|DUF11", "a___b", "a | b", "x||y", "A\tB", "plain", "NoNick.48.btsS|mlrA", "N.1.a__|_b"]


def _impls():
    import collect_islands
    import classify_and_analyze_islands
    import family_occupancy
    import island_marker_sensitivity
    import signatures
    return {"collect_islands.safe_island_id": collect_islands.safe_island_id,
            "island_marker_sensitivity.safe_island_id": island_marker_sensitivity.safe_island_id,
            "classify_and_analyze_islands.legacy_island_id": classify_and_analyze_islands.legacy_island_id,
            "family_occupancy.safe_island_id": family_occupancy.safe_island_id,
            "tools/signatures.safe_island_id": signatures.safe_island_id}


def test_canonical_rule_on_june_ids():
    """CC-16: the 35 distinct June ids map to pipe-free, separator-free ids that island_uid accepts."""
    assert len(JUNE_IDS) == 35
    out = [keys.safe_island_id(x) for x in JUNE_IDS]
    assert all("|" not in o and "__" not in o for o in out)
    assert len(set(out)) == len(out)
    assert keys.safe_island_id("NoNick.56.HYP|DUF11") == "NoNick.56.HYP_DUF11"
    for o in out:
        keys.island_uid("G0000_i1", o)


@pytest.mark.parametrize("name", ["collect_islands.safe_island_id", "island_marker_sensitivity.safe_island_id",
                                  "classify_and_analyze_islands.legacy_island_id",
                                  "family_occupancy.safe_island_id", "tools/signatures.safe_island_id"])
def test_every_copy_agrees_with_the_canonical_rule(name):
    """CC-16: each local copy of the rule gives the canonical result on every June id and on edge cases."""
    f = _impls()[name]
    for x in JUNE_IDS + EDGE:
        assert f(x) == keys.safe_island_id(x), (name, x, f(x), keys.safe_island_id(x))


def test_producer_strips_padding_legacy_readers_do_not():
    """CC-16 (documented divergence): collect_islands.safe_island_id, which writes every island_id the fixed
    pipeline produces, strips leading/trailing whitespace like the canonical rule; the MGE and family_occupancy
    legacy readers turn padding into '_'. Those readers run only behind explicit legacy flags on pre-fix tables,
    whose TIGER ids are never padded, so the difference cannot change a key. Pinned here so a change is noticed."""
    f = _impls()
    assert keys.safe_island_id(" NoNick.1.K ") == "NoNick.1.K" == f["collect_islands.safe_island_id"](" NoNick.1.K ")
    assert f["tools/signatures.safe_island_id"](" NoNick.1.K ") == "NoNick.1.K"
    assert f["island_marker_sensitivity.safe_island_id"](" NoNick.1.K ") == "NoNick.1.K"
    for name in ("classify_and_analyze_islands.legacy_island_id", "family_occupancy.safe_island_id"):
        assert f[name](" NoNick.1.K ") == "_NoNick.1.K_"
    assert not any(x != x.strip() for x in JUNE_IDS)
