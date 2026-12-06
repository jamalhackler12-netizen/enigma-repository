"""Tests for the hybrid dataset bio kernel."""

import math
import os
import tempfile

import numpy as np
import pytest

from enigma_engine.biokernel import (
    BASE_EDIT_WINDOW,
    SLUGCAS9_LIBRARY_POSITIONS,
    BioKernel,
    BioKernelEnsemble,
    Featurizer,
    HybridDataset,
    LinearRecurrentUnit,
    SequenceActivityRecord,
    Tier,
    build_hybrid,
    curated_records,
    load_nuclease_table,
    matches_motif,
    ndcg_at_k,
    pam_family,
    pearson,
    precision_at_k,
    load_sequence_display_source_data,
    ndcg_curve,
    precision_curve,
    simulate_records,
    simulate_variant_panel,
    spearman,
)


# --------------------------------------------------------------------------- #
# Records and schema
# --------------------------------------------------------------------------- #

def test_record_rejects_non_acgt():
    with pytest.raises(ValueError):
        SequenceActivityRecord(
            record_id="x", nuclease="SpCas9", protospacer="ACGTX", pam="AGG",
            activity=0.5, tier=Tier.SIMULATED,
        )


def test_record_rejects_out_of_range_activity():
    with pytest.raises(ValueError):
        SequenceActivityRecord(
            record_id="x", nuclease="SpCas9", protospacer="ACGT", pam="AGG",
            activity=1.4, tier=Tier.SIMULATED,
        )


def test_record_rejects_unknown_tier():
    with pytest.raises(ValueError):
        SequenceActivityRecord(
            record_id="x", nuclease="SpCas9", protospacer="ACGT", pam="AGG",
            activity=0.5, tier="guesswork",
        )


def test_group_defaults_to_variant_then_protospacer():
    with_variant = SequenceActivityRecord(
        record_id="a", nuclease="n", protospacer="ACGT", pam="AGG",
        activity=0.5, tier=Tier.CURATED, variant="N984G",
    )
    without = SequenceActivityRecord(
        record_id="b", nuclease="n", protospacer="ACGT", pam="AGG",
        activity=0.5, tier=Tier.CURATED,
    )
    assert with_variant.group == "N984G"
    assert without.group == "ACGT"


# --------------------------------------------------------------------------- #
# Motifs and PAM families
# --------------------------------------------------------------------------- #

def test_iupac_motif_matching():
    assert matches_motif("AGG", "NGG")
    assert not matches_motif("AGT", "NGG")
    assert matches_motif("TTTA", "TTTV")               # V = A, C or G
    assert matches_motif("TTTC", "TTTV")
    assert not matches_motif("TTTT", "TTTV")           # T is the one base V excludes
    assert matches_motif("CAGAGT", "NNGRRT")           # SaCas9: R = A or G at 4 and 5
    assert not matches_motif("CAGCAT", "NNGRRT")       # C at position 4 is not R
    assert not matches_motif("CAGAG", "NNGRRT")        # length mismatch never matches


def test_pam_family_buckets_nnan():
    assert pam_family("GTAA") == "NNAA"
    assert pam_family("CCAG") == "NNAG"
    assert pam_family("AGG") == "NGG"
    assert pam_family("ACGTACGT") == "other"


# --------------------------------------------------------------------------- #
# Curated tier
# --------------------------------------------------------------------------- #

def test_nuclease_table_loads_and_has_slug_variants():
    table = load_nuclease_table()
    assert "SpCas9" in table and "AsCas12a" in table
    assert table["SpCas9"]["pam_motif"] == "NGG"
    assert table["AsCas12a"]["pam_side"] == "5prime"
    assert any(k.startswith("SlugCas9-") for k in table)


def test_curated_tier_encodes_wt_as_inactive_and_broad_variants_as_strong():
    ds = HybridDataset(curated_records())
    assert len(ds) > 0
    assert ds.counts()[Tier.CURATED] == len(ds)

    wt = [r for r in ds if r.nuclease == "SlugCas9-WT"]
    grrcr = [r for r in ds if r.nuclease == "SlugCas9-GRRCR"]
    assert len(wt) == 4 and len(grrcr) == 4
    # WT is reported with no detectable NNAA/NNAT/NNAC activity and very weak NNAG
    assert max(r.activity for r in wt) < 0.2
    # GRRCR is reported strong across all four NNAN PAMs
    assert min(r.activity for r in grrcr) >= 0.8
    assert {r.pam_family for r in grrcr} == {"NNAA", "NNAT", "NNAC", "NNAG"}


def test_library_positions_match_the_5nnk_design():
    assert SLUGCAS9_LIBRARY_POSITIONS == (984, 985, 990, 1012, 1016)
    assert len(SLUGCAS9_LIBRARY_POSITIONS) == 5


# --------------------------------------------------------------------------- #
# Simulated tier and dataset mechanics
# --------------------------------------------------------------------------- #

def test_simulated_records_are_labelled_and_reproducible():
    a = simulate_records(n=50, seed=7, use_engine=False)
    b = simulate_records(n=50, seed=7, use_engine=False)
    assert all(r.tier == Tier.SIMULATED for r in a)
    assert all(r.source.startswith("simulated:") for r in a)
    assert [r.protospacer for r in a] == [r.protospacer for r in b]
    assert [r.activity for r in a] == [r.activity for r in b]


def test_different_seeds_give_different_records():
    a = simulate_records(n=50, seed=1, use_engine=False)
    b = simulate_records(n=50, seed=2, use_engine=False)
    assert [r.protospacer for r in a] != [r.protospacer for r in b]


def test_tier_views_and_counts():
    ds = build_hybrid(n_simulated=100, seed=3)
    counts = ds.counts()
    assert counts[Tier.SIMULATED] == 100
    assert counts[Tier.CURATED] > 0
    assert len(ds.tier(Tier.CURATED)) == counts[Tier.CURATED]
    assert len(ds) == sum(counts.values())


def test_provenance_lists_sources_per_tier():
    ds = build_hybrid(n_simulated=40, seed=4)
    prov = ds.provenance()
    assert set(prov) == {Tier.CURATED, Tier.SIMULATED}
    assert any("cheng2026" in s for s in prov[Tier.CURATED]["sources"])
    assert prov[Tier.SIMULATED]["n"] == 40


def test_fusion_weights_favour_curated_and_normalize_to_mean_one():
    ds = build_hybrid(n_simulated=200, seed=5)
    rows, w = ds.fuse()
    assert len(rows) == len(w)
    assert math.isclose(w.mean(), 1.0, rel_tol=1e-9)
    cur = np.array([wi for wi, r in zip(w, rows) if r.tier == Tier.CURATED])
    sim = np.array([wi for wi, r in zip(w, rows) if r.tier == Tier.SIMULATED])
    assert cur.mean() > sim.mean()


def test_split_is_group_disjoint_and_deterministic():
    ds = build_hybrid(n_simulated=300, seed=6)
    tr1, te1 = ds.split(test_fraction=0.25, seed=42)
    tr2, te2 = ds.split(test_fraction=0.25, seed=42)
    assert len(tr1) + len(te1) == len(ds)
    assert [r.record_id for r in te1] == [r.record_id for r in te2]
    train_groups = {r.group for r in tr1}
    test_groups = {r.group for r in te1}
    assert train_groups.isdisjoint(test_groups)
    assert len(te1) > 0 and len(tr1) > 0


def test_split_rejects_degenerate_fractions():
    ds = build_hybrid(n_simulated=10, seed=1)
    for bad in (0.0, 1.0, -0.2, 1.5):
        with pytest.raises(ValueError):
            ds.split(test_fraction=bad)


def test_csv_round_trip_preserves_records():
    ds = build_hybrid(n_simulated=25, seed=8)
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "hybrid.csv")
        ds.to_csv(path)
        back = HybridDataset.from_csv(path)
    assert len(back) == len(ds)
    assert {r.tier for r in back} == {r.tier for r in ds}       # declared tiers survive
    assert back[0].protospacer == ds[0].protospacer


# --------------------------------------------------------------------------- #
# Featurizer
# --------------------------------------------------------------------------- #

def test_sequence_tensor_shape_and_one_hot_rows():
    recs = simulate_records(n=5, seed=9, use_engine=False)
    f = Featurizer(max_len=32)
    X = f.sequence_tensor(recs)
    assert X.shape == (5, 32, Featurizer.N_SEQ_CHANNELS)
    # every occupied position has exactly one nucleotide channel set
    occupied = X[0, :24, : len("ACGT")].sum(axis=1)
    assert np.all(occupied == 1.0)


def test_pam_flag_marks_only_pam_positions():
    rec = SequenceActivityRecord(
        record_id="x", nuclease="SlugCas9-GRRCR", protospacer="A" * 20, pam="GTAA",
        activity=0.5, tier=Tier.SIMULATED,
    )
    X = Featurizer(max_len=32).sequence_tensor([rec])
    flag = X[0, :, 4]
    assert flag[:20].sum() == 0.0
    assert flag[20:24].sum() == 4.0


def test_base_edit_window_flag_covers_positions_four_to_eight():
    rec = simulate_records(n=1, seed=10, use_engine=False)[0]
    X = Featurizer(max_len=32).sequence_tensor([rec])
    window = X[0, :, 5]
    lo, hi = BASE_EDIT_WINDOW
    assert window[lo - 1 : hi].sum() == hi - lo + 1
    assert window[: lo - 1].sum() == 0.0
    assert window[hi:].sum() == 0.0


def test_static_matrix_width_matches_declared_dim():
    recs = curated_records()
    f = Featurizer(max_len=32, include_variant=True)
    S = f.static_matrix(recs)
    assert S.shape == (len(recs), f.static_dim)


def test_variant_vector_reads_slash_notation():
    f = Featurizer(include_variant=True)
    vec = f._variant_vector("N984G/S985R/M990R/E1012C/K1016R")
    assert vec.sum() == 5.0
    empty = f._variant_vector("")
    assert empty.sum() == 0.0


# --------------------------------------------------------------------------- #
# Linear Recurrent Unit
# --------------------------------------------------------------------------- #

def test_lru_is_stable_by_construction():
    for seed in range(5):
        lru = LinearRecurrentUnit(state_dim=32, seed=seed)
        assert lru.is_stable()
        assert np.all(lru.moduli < 1.0)


def test_ring_init_keeps_moduli_inside_the_requested_annulus():
    lru = LinearRecurrentUnit(state_dim=512, r_min=0.4, r_max=0.9, seed=1)
    assert lru.moduli.min() >= 0.4 - 1e-9
    assert lru.moduli.max() <= 0.9 + 1e-9


def test_gamma_normalization_matches_the_published_formula():
    lru = LinearRecurrentUnit(state_dim=64, seed=2)
    expected = np.sqrt(1.0 - np.abs(lru.lambda_diag) ** 2)
    np.testing.assert_allclose(lru.gamma, expected, rtol=1e-12)


def test_lru_rejects_an_unstable_annulus():
    with pytest.raises(ValueError):
        LinearRecurrentUnit(state_dim=8, r_min=0.5, r_max=1.0)
    with pytest.raises(ValueError):
        LinearRecurrentUnit(state_dim=8, r_min=0.9, r_max=0.4)


def test_states_follow_the_recurrence_exactly():
    lru = LinearRecurrentUnit(state_dim=8, input_dim=Featurizer.N_SEQ_CHANNELS, seed=3)
    rng = np.random.default_rng(0)
    X = rng.normal(size=(2, 7, Featurizer.N_SEQ_CHANNELS))
    H = lru.states(X)
    # recompute the first sequence by hand
    h = np.zeros(lru.state_dim, dtype=complex)
    for k in range(7):
        h = h * lru.lambda_diag + lru.gamma * (lru.B @ X[0, k])
        np.testing.assert_allclose(H[0, k], h, rtol=1e-10, atol=1e-12)


def test_forward_pass_does_not_blow_up_on_a_long_constant_input():
    lru = LinearRecurrentUnit(state_dim=64, r_min=0.8, r_max=0.99, seed=4)
    X = np.ones((1, 2000, Featurizer.N_SEQ_CHANNELS))
    H = lru.states(X)
    assert np.isfinite(H).all()
    # gamma normalization keeps the steady state bounded rather than growing with length
    assert np.abs(H[0, -1]).max() < 50.0


def test_states_reject_the_wrong_input_width():
    lru = LinearRecurrentUnit(state_dim=8, seed=5)
    with pytest.raises(ValueError):
        lru.states(np.zeros((2, 5, 3)))


def test_feature_dim_is_consistent():
    lru = LinearRecurrentUnit(state_dim=16, seed=6)
    X = np.zeros((3, 10, Featurizer.N_SEQ_CHANNELS))
    assert lru.features(X).shape == (3, lru.feature_dim)


# --------------------------------------------------------------------------- #
# Metrics
# --------------------------------------------------------------------------- #

def test_correlations_on_known_cases():
    y = np.array([1.0, 2.0, 3.0, 4.0])
    assert math.isclose(pearson(y, y), 1.0, rel_tol=1e-12)
    assert math.isclose(spearman(y, 2 * y + 1), 1.0, rel_tol=1e-12)
    assert math.isclose(spearman(y, -y), -1.0, rel_tol=1e-12)


def test_spearman_is_rank_based_not_value_based():
    y = np.array([1.0, 2.0, 3.0, 4.0])
    p = np.array([1.0, 10.0, 100.0, 1000.0])   # monotone but very non-linear
    assert math.isclose(spearman(y, p), 1.0, rel_tol=1e-12)
    assert pearson(y, p) < 0.95


def test_precision_and_ndcg_at_k_bounds():
    y = np.array([0.9, 0.8, 0.2, 0.1])
    perfect = y.copy()
    assert precision_at_k(y, perfect, k=2) == 1.0
    assert math.isclose(ndcg_at_k(y, perfect, k=2), 1.0, rel_tol=1e-12)
    worst = -y
    assert precision_at_k(y, worst, k=2) == 0.0
    assert 0.0 <= ndcg_at_k(y, worst, k=2) <= 1.0


def test_metrics_handle_constant_input_without_raising():
    y = np.ones(5)
    p = np.arange(5, dtype=float)
    assert math.isnan(pearson(y, p))
    assert 0.0 <= precision_at_k(y, p, k=2) <= 1.0


# --------------------------------------------------------------------------- #
# The kernel end to end
# --------------------------------------------------------------------------- #

def test_kernel_requires_fitting_before_predicting():
    k = BioKernel(state_dim=16, seed=0)
    with pytest.raises(RuntimeError):
        k.predict(simulate_records(n=2, seed=0, use_engine=False))


def test_kernel_refuses_an_empty_dataset():
    k = BioKernel(state_dim=16, seed=0)
    with pytest.raises(ValueError):
        k.fit(HybridDataset())


def test_kernel_recovers_held_out_signal():
    """The real check: fit on train, and rank held-out groups above chance."""
    ds = build_hybrid(n_simulated=900, seed=11)
    train, test = ds.split(test_fraction=0.3, seed=99)
    k = BioKernel(state_dim=64, alpha=1.0, seed=0).fit(train)
    report = k.evaluate(test, k=10)
    assert report["n"] > 50
    assert report["spearman"] > 0.5, report
    assert report["pearson"] > 0.5, report
    assert 0.0 <= report["ndcg_at_10"] <= 1.0


def test_predictions_stay_in_range():
    ds = build_hybrid(n_simulated=200, seed=12)
    k = BioKernel(state_dim=32, seed=0).fit(ds)
    p = k.predict(list(ds))
    assert p.min() >= 0.0 and p.max() <= 1.0


def test_fitting_is_deterministic():
    ds = build_hybrid(n_simulated=150, seed=13)
    a = BioKernel(state_dim=32, seed=0).fit(ds).predict(list(ds))
    b = BioKernel(state_dim=32, seed=0).fit(ds).predict(list(ds))
    np.testing.assert_allclose(a, b, rtol=1e-12)


def test_evaluate_reports_per_tier():
    ds = build_hybrid(n_simulated=300, seed=14)
    k = BioKernel(state_dim=32, seed=0).fit(ds)
    report = k.evaluate(ds, k=5)
    assert Tier.SIMULATED in report["per_tier"]
    assert "spearman" in report["per_tier"][Tier.SIMULATED]


def test_rank_candidates_returns_sorted_scores_with_notice():
    ds = build_hybrid(n_simulated=200, seed=15)
    k = BioKernel(state_dim=32, seed=0).fit(ds)
    cands = [r.protospacer for r in simulate_records(n=20, seed=16, use_engine=False)]
    ranked = k.rank_candidates(cands, pam="GTAA", top=5)
    assert len(ranked) == 5
    scores = [r["predicted_activity"] for r in ranked]
    assert scores == sorted(scores, reverse=True)
    assert all(r["pam_family"] == "NNAA" for r in ranked)
    assert "Simulation" in ranked[0]["notice"]


def test_summary_declares_stability_and_provenance():
    ds = build_hybrid(n_simulated=100, seed=17)
    k = BioKernel(state_dim=32, seed=0).fit(ds)
    s = k.summary()
    assert s["stable"] is True
    assert s["fitted"] is True
    assert 0.4 - 1e-9 <= s["modulus_range"][0] <= s["modulus_range"][1] <= 0.9 + 1e-9
    assert Tier.CURATED in s["training_provenance"]
    assert "Simulation" in s["notice"]


def test_simulation_notice_present_in_evaluation_output():
    ds = build_hybrid(n_simulated=60, seed=18)
    k = BioKernel(state_dim=16, seed=0).fit(ds)
    assert "no wet-lab protocol" in k.evaluate(ds)["notice"].lower()


# --------------------------------------------------------------------------- #
# Variant panel and curated conditioning
# --------------------------------------------------------------------------- #

def test_variant_panel_spans_every_named_variant():
    rows = simulate_variant_panel(n_per_variant=20, seed=0, use_engine=False)
    variants = {r.nuclease for r in rows}
    assert len(variants) >= 9
    assert "SlugCas9-WT" in variants and "SlugCas9-GRRCR" in variants
    assert all(r.tier == Tier.SIMULATED for r in rows)


def test_variant_panel_respects_curated_pam_preferences():
    """WT should come out near-inactive, the broad variants high."""
    rows = simulate_variant_panel(n_per_variant=60, seed=1, use_engine=False)
    wt = [r.activity for r in rows if r.nuclease == "SlugCas9-WT"]
    broad = [r.activity for r in rows if r.nuclease == "SlugCas9-GRRCR"]
    assert np.mean(wt) < 0.15
    assert np.mean(broad) > np.mean(wt) * 3


def test_curated_conditioning_flag_is_off_by_default_and_on_for_the_panel():
    plain = build_hybrid(n_simulated=50, seed=2)
    panel = build_hybrid(variant_panel=True, n_per_variant=20, seed=2)
    assert plain.has_curated_conditioning is False
    assert panel.has_curated_conditioning is True


def test_evaluate_warns_when_curated_metrics_are_not_independent():
    panel = build_hybrid(variant_panel=True, n_per_variant=60, seed=3)
    k = BioKernel(state_dim=32, seed=0).fit(panel)
    report = k.evaluate(panel, k=5)
    assert "curated_metrics_warning" in report
    assert "not an independent check" in report["curated_metrics_warning"]

    plain = build_hybrid(n_simulated=400, seed=3)
    k2 = BioKernel(state_dim=32, seed=0).fit(plain)
    assert "curated_metrics_warning" not in k2.evaluate(plain, k=5)


def test_panel_groups_keep_variant_and_protospacer_together():
    rows = simulate_variant_panel(n_per_variant=15, seed=4, use_engine=False)
    assert all("|" in r.group for r in rows)
    ds = HybridDataset(rows)
    train, test = ds.split(test_fraction=0.3, seed=5)
    assert {r.group for r in train}.isdisjoint({r.group for r in test})


# --------------------------------------------------------------------------- #
# Ensemble
# --------------------------------------------------------------------------- #

def test_ensemble_rejects_zero_members():
    with pytest.raises(ValueError):
        BioKernelEnsemble(n_members=0)


def test_ensemble_members_use_distinct_recurrences():
    ens = BioKernelEnsemble(n_members=3, state_dim=32, seed=0)
    moduli = [m.lru.moduli for m in ens.members]
    assert not np.allclose(moduli[0], moduli[1])
    assert all(m.lru.is_stable() for m in ens.members)


def test_ensemble_averages_member_predictions():
    ds = build_hybrid(variant_panel=True, n_per_variant=40, seed=6)
    ens = BioKernelEnsemble(n_members=3, state_dim=32, alpha=1.0, seed=0).fit(ds)
    rows = list(ds)[:25]
    members = np.vstack([m.predict(rows) for m in ens.members])
    np.testing.assert_allclose(ens.predict(rows), np.clip(members.mean(axis=0), 0, 1), rtol=1e-12)


def test_member_spread_is_non_negative_and_finite():
    ds = build_hybrid(variant_panel=True, n_per_variant=40, seed=7)
    ens = BioKernelEnsemble(n_members=4, state_dim=32, seed=0).fit(ds)
    spread = ens.member_spread(list(ds)[:30])
    assert np.all(spread >= 0.0) and np.isfinite(spread).all()


def test_ensemble_beats_its_worst_member_on_held_out_data():
    ds = build_hybrid(variant_panel=True, n_per_variant=200, seed=8)
    train, test = ds.split(test_fraction=0.3, seed=9)
    singles = [
        BioKernel(state_dim=128, alpha=10.0, seed=s).fit(train)
        .evaluate(test, k=10, per_tier=False)["spearman"]
        for s in range(4)
    ]
    ens = BioKernelEnsemble(n_members=4, state_dim=128, alpha=10.0, seed=0).fit(train)
    pooled = ens.evaluate(test, k=10, per_tier=False)["spearman"]
    assert pooled > min(singles)


def test_ensemble_summary_declares_itself():
    ds = build_hybrid(variant_panel=True, n_per_variant=30, seed=10)
    s = BioKernelEnsemble(n_members=3, state_dim=32, seed=0).fit(ds).summary()
    assert s["ensemble"] is True and s["n_members"] == 3
    assert s["curated_conditioned_training"] is True


def test_ensemble_requires_fitting():
    ens = BioKernelEnsemble(n_members=2, state_dim=16, seed=0)
    with pytest.raises(RuntimeError):
        ens.predict(simulate_records(n=2, seed=0, use_engine=False))


# --------------------------------------------------------------------------- #
# Paper-matching evaluation protocol (Cheng et al. 2026)
# --------------------------------------------------------------------------- #

def test_three_way_split_matches_the_published_ratio():
    ds = build_hybrid(variant_panel=True, n_per_variant=200, seed=20)
    tr, va, te = ds.split_three_way(ratios=(8, 1, 1), seed=1)
    n = len(ds)
    assert len(tr) + len(va) + len(te) == n
    # 8:1:1 on group counts, so allow slack from uneven group sizes
    assert 0.70 < len(tr) / n < 0.90
    assert 0.03 < len(va) / n < 0.18
    assert 0.03 < len(te) / n < 0.18


def test_three_way_split_is_group_disjoint_and_deterministic():
    ds = build_hybrid(variant_panel=True, n_per_variant=150, seed=21)
    a = ds.split_three_way(seed=5)
    b = ds.split_three_way(seed=5)
    for x, y in zip(a, b):
        assert [r.record_id for r in x] == [r.record_id for r in y]
    gt, gv, ge = ({r.group for r in part} for part in a)
    assert gt.isdisjoint(gv) and gt.isdisjoint(ge) and gv.isdisjoint(ge)


def test_three_way_split_rejects_bad_ratios():
    ds = build_hybrid(n_simulated=40, seed=22)
    for bad in ((8, 1), (8, 1, 0), (-1, 1, 1), (8, 1, 1, 1)):
        with pytest.raises(ValueError):
            ds.split_three_way(ratios=bad)


def test_validation_split_lets_tuning_avoid_the_test_set():
    """The point of three splits: pick a hyperparameter without touching test."""
    ds = build_hybrid(variant_panel=True, n_per_variant=250, seed=23)
    tr, va, te = ds.split_three_way(seed=7)
    scored = {}
    for alpha in (0.1, 1.0, 10.0):
        k = BioKernel(state_dim=64, alpha=alpha, seed=0).fit(tr)
        scored[alpha] = k.evaluate(va, k=10, per_tier=False)["spearman"]
    best = max(scored, key=scored.get)
    final = BioKernel(state_dim=64, alpha=best, seed=0).fit(tr)
    held = final.evaluate(te, k=10, per_tier=False)
    assert held["spearman"] > 0.4
    assert len(scored) == 3


def test_precision_curve_is_monotone_at_k1_and_bounded():
    y = np.array([0.9, 0.8, 0.7, 0.2, 0.1])
    perfect = y.copy()
    curve = precision_curve(y, perfect, k_max=5)
    assert set(curve) == {1, 2, 3, 4, 5}
    assert all(v == 1.0 for v in curve.values())
    assert all(0.0 <= v <= 1.0 for v in precision_curve(y, -y, k_max=5).values())


def test_ndcg_curve_is_one_for_a_perfect_ranking():
    y = np.array([0.9, 0.8, 0.7, 0.2, 0.1])
    curve = ndcg_curve(y, y.copy(), k_max=5)
    assert all(math.isclose(v, 1.0, rel_tol=1e-12) for v in curve.values())


def test_curves_respect_k_max_and_dataset_size():
    y = np.arange(10, dtype=float) / 10
    p = y.copy()
    assert max(precision_curve(y, p, k_max=200)) == 10
    assert max(ndcg_curve(y, p, k_max=200)) == 10
    assert precision_curve(y[:0], p[:0], k_max=5) == {}


def test_evaluate_curves_reports_per_pam_family():
    ds = build_hybrid(variant_panel=True, n_per_variant=200, seed=24)
    tr, _, te = ds.split_three_way(seed=9)
    k = BioKernel(state_dim=64, alpha=1.0, seed=0).fit(tr)
    rep = k.evaluate_curves(te, k_max=200)
    assert rep["k_max"] == 200
    assert set(rep["overall"]) == {"precision", "ndcg"}
    fams = rep["per_pam_family"]
    assert {"NNAA", "NNAT", "NNAC", "NNAG"} <= set(fams)
    for fam, block in fams.items():
        assert 1 in block["precision"] and block["n"] >= 5
        assert all(0.0 <= v <= 1.0 for v in block["precision"].values())


# --------------------------------------------------------------------------- #
# Source Data loader (refuses to guess)
# --------------------------------------------------------------------------- #

def test_source_data_loader_reads_a_csv_as_the_supplied_tier():
    import csv as _csv
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "source.csv")
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = _csv.writer(fh)
            w.writerow(["variant", "pam", "activity"])
            for i, v in enumerate(["SWEAR", "GRRCR", "ADRRK", "NWMKW"]):
                for fam in ("NNAA", "NNAT", "NNAC", "NNAG"):
                    w.writerow([v, fam, 1.0 + i + len(fam)])
        ds = load_sequence_display_source_data(path)
    assert len(ds) == 16
    assert all(r.tier == Tier.SUPPLIED for r in ds)
    assert all(r.units == "rescaled_0_1" for r in ds)
    assert all("raw_activity" in r.meta for r in ds)
    assert {r.pam_family for r in ds} == {"NNAA", "NNAT", "NNAC", "NNAG"}
    acts = [r.activity for r in ds]
    assert min(acts) == 0.0 and max(acts) == 1.0


def test_source_data_loader_refuses_to_guess_a_missing_column():
    import csv as _csv
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "odd.csv")
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = _csv.writer(fh)
            w.writerow(["col_one", "col_two", "col_three"])
            w.writerow(["a", "b", "1.0"])
        with pytest.raises(ValueError) as exc:
            load_sequence_display_source_data(path)
    msg = str(exc.value)
    assert "cannot identify" in msg
    assert "col_one" in msg            # it reports what it actually found
    assert "rather than letting this guess" in msg


def test_source_data_loader_rejects_an_unknown_extension_and_empty_file():
    with tempfile.TemporaryDirectory() as d:
        bad = os.path.join(d, "x.parquet")
        open(bad, "w").close()
        with pytest.raises(ValueError, match="unsupported"):
            load_sequence_display_source_data(bad)
        empty = os.path.join(d, "e.csv")
        open(empty, "w").write("variant,pam,activity\n")
        with pytest.raises(ValueError, match="no rows"):
            load_sequence_display_source_data(empty)


def test_supplied_tier_outweighs_simulated_when_fused():
    import csv as _csv
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "s.csv")
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = _csv.writer(fh)
            w.writerow(["variant", "pam", "activity"])
            for i in range(20):
                w.writerow([f"V{i}", "NNAA", float(i)])
        supplied = load_sequence_display_source_data(path)
    ds = build_hybrid(n_simulated=200, seed=25)
    ds.extend(list(supplied))
    rows, w = ds.fuse()
    sup = np.array([wi for wi, r in zip(w, rows) if r.tier == Tier.SUPPLIED])
    sim = np.array([wi for wi, r in zip(w, rows) if r.tier == Tier.SIMULATED])
    assert sup.mean() > sim.mean() * 3
    assert ds.provenance()[Tier.SUPPLIED]["n"] == 20
