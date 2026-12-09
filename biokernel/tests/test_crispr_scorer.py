"""The engine's own guide scorer is discovered, and is on-target only.

`biokernel._engine_guide_score` probes `ENGINE_SCORER_NAMES` on
`enigma_engine.crispr`. These tests check the seam is actually closed: the
engine uses `crispr.score_guide` and does not fall through to
`_fallback_guide_score`.
"""

import importlib

import pytest

from enigma_engine import crispr
from enigma_engine.biokernel import (
    ENGINE_SCORER_NAMES,
    _engine_guide_score,
    _fallback_guide_score,
    load_nuclease_table,
    simulate_records,
)

SPACER = "GACCTGCATGAAGTCAGCTG"


def test_module_exposes_a_probed_name():
    assert "score_guide" in ENGINE_SCORER_NAMES
    assert callable(crispr.score_guide)


def test_engine_scorer_is_found_and_is_not_the_fallback(monkeypatch):
    def boom(*a, **k):  # pragma: no cover - must never be called
        raise AssertionError("_fallback_guide_score was reached")

    monkeypatch.setattr("enigma_engine.biokernel._fallback_guide_score", boom)
    val = _engine_guide_score(SPACER, "GTAA", "SlugCas9-GRRCR")
    assert val is not None
    assert 0.0 <= val <= 1.0


def test_simulate_records_tags_the_engine_scorer(monkeypatch):
    def boom(*a, **k):  # pragma: no cover
        raise AssertionError("_fallback_guide_score was reached")

    monkeypatch.setattr("enigma_engine.biokernel._fallback_guide_score", boom)
    rows = simulate_records(n=25, seed=3)
    assert rows
    assert all(r.meta["scorer"] == "engine.crispr" for r in rows)
    assert all(r.source == "simulated:engine.crispr" for r in rows)


def test_score_is_normalised_and_deterministic():
    table = load_nuclease_table()
    nuc = next(iter(table))
    import random

    rng = random.Random(11)
    for _ in range(400):
        proto = "".join(rng.choice("ACGT") for _ in range(20))
        a = crispr.score_guide(proto, pam="GTAA", nuclease=nuc)
        b = crispr.score_guide(proto, pam="GTAA", nuclease=nuc)
        assert a == b
        assert 0.0 <= a <= 1.0


def test_signature_tolerates_positional_only_call():
    assert 0.0 <= crispr.score_guide(SPACER) <= 1.0
    assert crispr.score_guide("") == 0.0


def test_documented_terms_move_the_score_in_the_stated_direction():
    mid_gc = crispr.score_guide("ACGTACGTACGTACGTACGT")
    at_rich = crispr.score_guide("ATATATATATATATATATAT")
    gc_rich = crispr.score_guide("GCGCGCGCGCGCGCGCGCGC")
    assert mid_gc > at_rich
    assert mid_gc > gc_rich

    clean = "GACCTGCATGAAGTCAGCTG"
    homo = "GACCTGCATGAAGTCAAAAA"
    assert crispr.score_guide(homo) < crispr.score_guide(clean)
    # Poly-T (a Pol III terminator) is penalised at least as hard as poly-A.
    polyt = "GACCTGCATGAAGTCTTTTT"
    assert crispr.score_guide(polyt) <= crispr.score_guide(homo)


def test_components_are_inspectable_and_provenance_is_declared():
    comp = crispr.score_components(SPACER, pam="GTAA")
    for key in ("gc", "seed_stability", "homopolymer", "pam_proximal", "pam"):
        assert key in comp and comp[key] > 0.0
    # On-target activity model, simulated tier -- never an off-target/CFD score.
    assert crispr.SCORE_TIER == "simulated"
    assert "on_target" in crispr.SCORE_BASIS
    # The docstrings disclaim off-target/CFD use rather than claiming it.
    assert "not an off-target or CFD risk score" in crispr.score_guide.__doc__
    assert "CFD" in crispr.__doc__ and "off-target risk" in crispr.__doc__


def test_env_override_still_resolves_to_this_module(monkeypatch):
    monkeypatch.setenv("ENIGMA_CRISPR_SCORER", "on_target_score")
    importlib.reload(crispr)
    assert _engine_guide_score(SPACER, "GTAA", "SlugCas9-GRRCR") is not None
