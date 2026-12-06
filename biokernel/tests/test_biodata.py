"""Tests for the additional record schemas and the cross-schema registry."""

import math
import os
import tempfile

import numpy as np
import pytest

from enigma_engine.biokernel import BASE_EDIT_WINDOW, Tier
from enigma_engine.biodata import (
    AMPLIFICATION,
    EDITOR_CLASSES,
    NO_CURATED_NOTES,
    PRIME_EDITOR_SYSTEMS,
    SCALES,
    BaseEditRecord,
    DatasetRegistry,
    DetectionRecord,
    OffTargetRecord,
    PrimeEditRecord,
    build_registry,
    curated_base_edit_records,
    curated_detection_records,
    curated_off_target_records,
    curated_prime_edit_records,
    hamming_profile,
    seed_weighted_off_target_score,
    simulate_base_edits,
    simulate_off_targets,
)


# --------------------------------------------------------------------------- #
# Scales
# --------------------------------------------------------------------------- #

def test_scales_declare_direction_and_bounds():
    assert SCALES["relative_activity"].direction == "higher_is_better"
    assert SCALES["log10_molar_lod"].direction == "lower_is_better"
    with pytest.raises(ValueError):
        SCALES["relative_activity"].validate(1.5)
    with pytest.raises(ValueError):
        SCALES["log10_molar_lod"].validate(3.0)


def test_record_types_do_not_share_one_scale():
    assert OffTargetRecord.scale is not DetectionRecord.scale
    assert DetectionRecord.scale.units == "log10 M"


# --------------------------------------------------------------------------- #
# Off-target
# --------------------------------------------------------------------------- #

def test_hamming_profile_is_one_based_and_length_checked():
    assert hamming_profile("ACGT", "ACGT") == ()
    assert hamming_profile("ACGT", "TCGT") == (1,)
    assert hamming_profile("ACGT", "TCGA") == (1, 4)
    with pytest.raises(ValueError):
        hamming_profile("ACG", "ACGT")


def test_off_target_derives_mismatches_from_sequence():
    r = OffTargetRecord(
        record_id="x", nuclease="SpCas9",
        guide="ACGTACGTACGTACGTACGT",
        target="ACGTACGTACGTACGTACGA",
        pam="AGG", cleavage=0.3, tier=Tier.SIMULATED, seed_len=10,
    )
    assert r.mismatch_positions == (20,)
    assert r.n_mismatches == 1
    assert r.seed_mismatches == 1          # position 20 is PAM-proximal
    assert not r.is_on_target


def test_seed_window_follows_pam_side():
    kw = dict(record_id="x", nuclease="n", guide="A" * 20, target="A" * 19 + "C",
              pam="", cleavage=0.5, tier=Tier.SIMULATED, seed_len=10)
    three = OffTargetRecord(pam_side="3prime", **kw)
    five = OffTargetRecord(pam_side="5prime", **kw)
    assert three.seed_positions == tuple(range(11, 21))
    assert five.seed_positions == tuple(range(1, 11))
    assert three.seed_mismatches == 1 and five.seed_mismatches == 0


def test_off_target_rejects_length_mismatch_and_bad_pam_side():
    with pytest.raises(ValueError):
        OffTargetRecord(record_id="x", nuclease="n", guide="ACGT", target="ACG",
                        pam="", cleavage=0.5, tier=Tier.SIMULATED)
    with pytest.raises(ValueError):
        OffTargetRecord(record_id="x", nuclease="n", guide="ACGT", target="ACGT",
                        pam="", cleavage=0.5, tier=Tier.SIMULATED, pam_side="sideways")


def test_seed_mismatches_cost_more_than_distal_ones():
    guide = "ACGTACGTACGTACGTACGT"
    distal = "TCGTACGTACGTACGTACGT"     # position 1
    proximal = "ACGTACGTACGTACGTACGA"   # position 20
    s_distal = seed_weighted_off_target_score(guide, distal)
    s_prox = seed_weighted_off_target_score(guide, proximal)
    assert s_distal > s_prox
    assert seed_weighted_off_target_score(guide, guide) == 1.0


def test_off_target_score_penalises_a_failing_pam():
    g = "ACGTACGTACGTACGTACGT"
    ok = seed_weighted_off_target_score(g, g, pam="AGG", pam_motif="NGG")
    bad = seed_weighted_off_target_score(g, g, pam="AAT", pam_motif="NGG")
    assert ok == 1.0
    assert math.isclose(bad, 0.1, rel_tol=1e-9)


def test_off_target_has_no_curated_tier_and_says_why():
    assert curated_off_target_records() == []
    assert "GUIDE-seq" in NO_CURATED_NOTES["off_target"]


def test_simulated_off_targets_span_the_mismatch_range():
    rows = simulate_off_targets(n_guides=8, per_guide=30, seed=0, max_mismatches=5)
    counts = {r.n_mismatches for r in rows}
    assert counts.issuperset({0, 1, 2, 3})
    assert all(r.tier == Tier.SIMULATED for r in rows)
    on = [r.cleavage for r in rows if r.n_mismatches == 0 and r.pam.endswith("GG")]
    many = [r.cleavage for r in rows if r.n_mismatches >= 4]
    assert np.mean(on) > np.mean(many)


def test_simulated_off_targets_use_real_reference_when_given():
    ref = "ACGT" * 200
    rows = simulate_off_targets(n_guides=5, per_guide=4, seed=1, reference=ref)
    assert all(r.meta["substrate"] == "reference" for r in rows)
    assert all(r.guide in ref for r in rows)
    assert all(r.locus.startswith("reference:") for r in rows)


def test_unknown_nuclease_is_refused_not_guessed():
    with pytest.raises(ValueError):
        simulate_off_targets(n_guides=1, nuclease="NotACas9")


# --------------------------------------------------------------------------- #
# Base editing
# --------------------------------------------------------------------------- #

def test_base_edit_requires_the_right_substrate_base():
    # position 1 of this protospacer is G, which no editor class edits
    with pytest.raises(ValueError, match="edits A"):
        BaseEditRecord(record_id="x", protospacer="GCACACAAAGCCCTTTCACA", pam="AGG",
                       editor_class="ABE", target_position=1,
                       edit_fraction=0.5, tier=Tier.SIMULATED)


def test_base_edit_accepts_a_matching_position():
    r = BaseEditRecord(record_id="x", protospacer="GCACACAAAGCCCTTTCACA", pam="AGG",
                       editor_class="ABE", target_position=3,
                       edit_fraction=0.5, tier=Tier.SIMULATED)
    assert r.protospacer[2] == "A"
    assert r.in_window is False             # position 3 sits just outside 4-8
    assert 3 in r.editable_positions


def test_in_window_flag_matches_the_published_window():
    lo, hi = BASE_EDIT_WINDOW
    proto = "AAAAAAAAAAAAAAAAAAAA"
    inside = BaseEditRecord(record_id="a", protospacer=proto, pam="AGG",
                            editor_class="ABE", target_position=lo,
                            edit_fraction=0.5, tier=Tier.SIMULATED)
    outside = BaseEditRecord(record_id="b", protospacer=proto, pam="AGG",
                             editor_class="ABE", target_position=hi + 1,
                             edit_fraction=0.5, tier=Tier.SIMULATED)
    assert inside.in_window and not outside.in_window
    assert inside.in_window_substrate == tuple(range(lo, hi + 1))


def test_base_edit_rejects_out_of_range_position_and_unknown_class():
    with pytest.raises(ValueError):
        BaseEditRecord(record_id="x", protospacer="AAAA", pam="", editor_class="ABE",
                       target_position=9, edit_fraction=0.5, tier=Tier.SIMULATED)
    with pytest.raises(ValueError):
        BaseEditRecord(record_id="x", protospacer="AAAA", pam="", editor_class="XYZ",
                       target_position=1, edit_fraction=0.5, tier=Tier.SIMULATED)


def test_editor_classes_cover_the_three_reviewed_types():
    assert set(EDITOR_CLASSES) == {"CBE", "ABE", "CGBE"}
    assert EDITOR_CLASSES["ABE"]["from"] == "A" and EDITOR_CLASSES["ABE"]["to"] == "G"


def test_curated_base_edits_are_window_geometry_not_measurements():
    rows = curated_base_edit_records()
    assert rows and all(r.tier == Tier.CURATED for r in rows)
    assert all(r.meta["kind"] == "window_geometry_prior" for r in rows)
    inside = [r.edit_fraction for r in rows if r.in_window]
    outside = [r.edit_fraction for r in rows if not r.in_window]
    assert min(inside) > max(outside)


def test_simulated_base_edits_peak_inside_the_window():
    rows = simulate_base_edits(n=400, editor_class="ABE", seed=0)
    lo, hi = BASE_EDIT_WINDOW
    inside = [r.edit_fraction for r in rows if r.in_window]
    outside = [r.edit_fraction for r in rows if not r.in_window]
    assert np.mean(inside) > np.mean(outside) * 2


def test_bystander_count_tracks_competing_substrate():
    rows = simulate_base_edits(n=200, editor_class="CBE", seed=3)
    assert any(r.bystander_count > 0 for r in rows)
    assert all(r.bystander_count == max(0, len(r.in_window_substrate) - 1) or
               not r.in_window for r in rows)


# --------------------------------------------------------------------------- #
# Prime editing
# --------------------------------------------------------------------------- #

def test_prime_edit_carries_three_independent_sequence_fields():
    r = PrimeEditRecord(
        record_id="x", spacer="ACGTACGTACGTACGTACGT",
        primer_binding_site="ACGTACGTACGT", rt_template="TTGACCA",
        edit_type="substitution", edit_length=1, efficiency=0.3,
        tier=Tier.SUPPLIED, pe_system="PE2",
    )
    assert r.extension_length == len("ACGTACGTACGT") + len("TTGACCA")
    assert 0.0 <= r.pbs_gc <= 1.0


def test_prime_edit_requires_every_sequence_field():
    base = dict(record_id="x", spacer="ACGT", primer_binding_site="ACGT",
                rt_template="ACGT", edit_type="substitution", edit_length=1,
                efficiency=0.2, tier=Tier.SUPPLIED)
    for field in ("spacer", "primer_binding_site", "rt_template"):
        bad = dict(base); bad[field] = ""
        with pytest.raises(ValueError):
            PrimeEditRecord(**bad)


def test_pe3_requires_a_second_nick_and_others_refuse_one():
    base = dict(record_id="x", spacer="ACGT", primer_binding_site="ACGT",
                rt_template="ACGT", edit_type="insertion", edit_length=3,
                efficiency=0.2, tier=Tier.SUPPLIED)
    with pytest.raises(ValueError, match="second nick"):
        PrimeEditRecord(pe_system="PE3", **base)
    with pytest.raises(ValueError, match="no second nick"):
        PrimeEditRecord(pe_system="PE2", nick_offset=40, **base)
    ok = PrimeEditRecord(pe_system="PE3", nick_offset=40, **base)
    assert ok.nick_offset == 40


def test_prime_edit_rejects_a_zero_length_substitution():
    with pytest.raises(ValueError):
        PrimeEditRecord(record_id="x", spacer="ACGT", primer_binding_site="ACGT",
                        rt_template="ACGT", edit_type="substitution", edit_length=0,
                        efficiency=0.2, tier=Tier.SUPPLIED)


def test_prime_edit_has_no_curated_efficiencies_and_says_why():
    assert curated_prime_edit_records() == []
    assert "3-fold" in NO_CURATED_NOTES["prime_edit"]
    assert set(PRIME_EDITOR_SYSTEMS) == {"PE1", "PE2", "PE3"}
    assert PRIME_EDITOR_SYSTEMS["PE3"]["extra_nick"] is True
    # architecture is recorded, efficiency is not
    assert all("efficiency" not in k for k in PRIME_EDITOR_SYSTEMS["PE2"]
               if k != "relative_to_pe1")


# --------------------------------------------------------------------------- #
# Detection
# --------------------------------------------------------------------------- #

def test_detection_stores_log10_and_labels_magnitude():
    r = DetectionRecord(record_id="x", analyte_class="miRNA", analyte_name="miR-21",
                        lod_molar=0.1e-18, tier=Tier.CURATED)
    assert math.isclose(r.log10_lod, -19.0, rel_tol=1e-12)
    assert "aM" in r.sensitivity_label


def test_detection_rejects_non_positive_concentration():
    for bad in (0.0, -1e-12):
        with pytest.raises(ValueError):
            DetectionRecord(record_id="x", analyte_class="RNA", analyte_name="n",
                            lod_molar=bad, tier=Tier.CURATED)


def test_detection_rejects_unknown_vocabulary():
    for override in ({"analyte_class": "protein"}, {"amplification": "PCR"},
                     {"readout": "telepathy"}):
        kwargs = dict(record_id="x", analyte_class="RNA", analyte_name="n",
                      lod_molar=1e-12, tier=Tier.CURATED)
        kwargs.update(override)
        with pytest.raises(ValueError):
            DetectionRecord(**kwargs)


def test_curated_detection_transcribes_six_reported_limits():
    rows = curated_detection_records()
    assert len(rows) == 6
    assert all(r.tier == Tier.CURATED for r in rows)
    assert all("yin2026" in r.source for r in rows)
    lods = sorted(r.lod_molar for r in rows)
    assert math.isclose(lods[0], 1e-19, rel_tol=1e-9)    # 0.1 aM autocatalytic
    assert math.isclose(lods[-1], 1e-11, rel_tol=1e-9)   # 10 pM direct
    # amplification buys orders of magnitude; check the direction holds
    direct = [r.log10_lod for r in rows if r.amplification == "none"]
    amped = [r.log10_lod for r in rows if r.amplification != "none"]
    assert max(amped) < min(direct)


def test_curated_detection_records_no_reagent_concentrations():
    """Rule 11: a limit of detection is a result, a reagent concentration is a protocol."""
    for r in curated_detection_records():
        blob = " ".join(str(v).lower() for v in r.meta.values())
        assert "nm cas9" not in blob
        assert not hasattr(r, "cas9_concentration")


def test_amplification_vocabulary_matches_the_paper():
    assert set(AMPLIFICATION) == {"none", "RPA", "RT-RPA", "autocatalytic"}


# --------------------------------------------------------------------------- #
# Registry
# --------------------------------------------------------------------------- #

def test_registry_refuses_to_mix_scales_in_one_collection():
    reg = DatasetRegistry()
    mixed = curated_detection_records() + curated_base_edit_records()
    with pytest.raises(ValueError, match="mixes scales"):
        reg.register("bad", mixed)


def test_registry_refuses_pooling_across_scales():
    reg = build_registry(seed=0, n_off_target_guides=4, n_base_edits=20)
    with pytest.raises(ValueError, match="different scales"):
        reg.assert_comparable("detection", "base_edit")
    assert reg.assert_comparable("base_edit").key == "edit_fraction"


def test_registry_requires_a_reason_for_an_empty_collection():
    reg = DatasetRegistry()
    with pytest.raises(ValueError, match="saying why"):
        reg.register("prime_edit", [])
    reg.register("prime_edit", [], note=NO_CURATED_NOTES["prime_edit"])
    assert reg.get("prime_edit") == []
    assert "3-fold" in reg.note("prime_edit")


def test_registry_reports_provenance_per_collection():
    reg = build_registry(seed=1, n_off_target_guides=4, n_base_edits=20)
    prov = reg.provenance()
    assert prov["detection"]["direction"] == "lower_is_better"
    assert prov["base_edit"]["direction"] == "higher_is_better"
    assert any("yin2026" in s for s in prov["detection"]["sources"])
    assert prov["prime_edit"]["n"] == 0


def test_registry_split_is_group_disjoint_and_deterministic():
    reg = build_registry(seed=2, n_off_target_guides=12, n_base_edits=60)
    a1, b1 = reg.split("off_target", test_fraction=0.3, seed=7)
    a2, b2 = reg.split("off_target", test_fraction=0.3, seed=7)
    assert [r.record_id for r in b1] == [r.record_id for r in b2]
    assert {r.group for r in a1}.isdisjoint({r.group for r in b1})
    assert len(a1) + len(b1) == len(reg.get("off_target"))


def test_registry_value_of_reads_each_schema():
    reg = build_registry(seed=3, n_off_target_guides=2, n_base_edits=10)
    for name in ("off_target", "base_edit", "detection"):
        rows = reg.get(name)
        assert all(isinstance(reg.value_of(r), float) for r in rows)
    with pytest.raises(TypeError):
        reg.value_of(object())


def test_registry_csv_export_round_trips_headers():
    reg = build_registry(seed=4, n_off_target_guides=3, n_base_edits=15)
    with tempfile.TemporaryDirectory() as d:
        path = reg.to_csv("detection", os.path.join(d, "det.csv"))
        text = open(path, encoding="utf-8").read()
    assert "log10_lod" in text and "sensitivity_label" in text
    assert "yin2026" in text


def test_registry_csv_refuses_an_empty_collection():
    reg = build_registry(seed=5, n_off_target_guides=2, n_base_edits=10)
    with tempfile.TemporaryDirectory() as d:
        with pytest.raises(ValueError):
            reg.to_csv("prime_edit", os.path.join(d, "pe.csv"))


def test_curated_absence_is_distinct_from_an_empty_collection():
    """A populated collection can still have no curated tier.

    off_target carries a thousand simulated rows and zero curated ones, so it is
    not `empty_by_design`; reporting only that key would let a reader conclude
    there is one honest absence when there are two.
    """
    reg = build_registry(seed=7, n_off_target_guides=8, n_base_edits=20)
    s = reg.summary()
    assert list(s["empty_by_design"]) == ["prime_edit"]
    assert set(s["curated_absent_by_design"]) == {"off_target", "prime_edit"}

    # off_target is populated, which is exactly why it is not "empty"
    assert len(reg.get("off_target")) > 0
    assert reg.counts()["off_target"][Tier.CURATED] == 0

    # every listed absence carries its stated reason, not a bare flag
    for name, reason in s["curated_absent_by_design"].items():
        assert reason == NO_CURATED_NOTES[name]
        assert len(reason) > 80


def test_curated_absence_excludes_collections_that_have_a_curated_tier():
    reg = build_registry(seed=8, n_off_target_guides=4, n_base_edits=20)
    absent = reg.curated_absent_by_design()
    assert "detection" not in absent      # six reported limits of detection
    assert "base_edit" not in absent      # window geometry priors
    assert reg.counts()["detection"][Tier.CURATED] == 6


def test_registry_summary_lists_empty_by_design():
    reg = build_registry(seed=6, n_off_target_guides=2, n_base_edits=10)
    s = reg.summary()
    assert "prime_edit" in s["empty_by_design"]
    assert s["total_records"] == len(reg)
    assert set(s["collections"]) == {"off_target", "base_edit", "prime_edit", "detection"}


# --------------------------------------------------------------------------- #
# Documentation invariants
# --------------------------------------------------------------------------- #

def test_docs_assert_no_hardcoded_test_count():
    """No prose file may state a test count.

    This exists because discipline failed. A stale "161 tests" survived in five
    separate locations across three files; two review passes each found some and
    missed others, and one fix searched for "161 tests" while the surviving line
    read "161 passed". The count belongs in HANDOFF.json, which is computed. A
    machine check is the only thing that holds this invariant, so here it is.
    """
    import pathlib
    import re

    root = pathlib.Path(__file__).resolve().parent.parent
    pattern = re.compile(r"\d{2,}\s*(?:passed|tests\b)", re.IGNORECASE)
    offenders = []
    for md in sorted(root.glob("*.md")) + sorted(root.glob("*/*.md")):
        for lineno, line in enumerate(md.read_text(encoding="utf-8").splitlines(), 1):
            if pattern.search(line):
                offenders.append(f"{md.relative_to(root)}:{lineno}: {line.strip()[:70]}")
    assert not offenders, (
        "prose must not state a test count; read HANDOFF.json tests.summary instead:\n"
        + "\n".join(offenders))


def test_docs_point_at_the_computed_manifest():
    """The redirect has to actually be there, or the rule above just deletes information."""
    import pathlib

    root = pathlib.Path(__file__).resolve().parent.parent
    for name in ("README-biokernel.md", "AGENTS.md", "HANDOFF.md"):
        text = (root / name).read_text(encoding="utf-8")
        assert "HANDOFF.json" in text, f"{name} does not point at the manifest"


# --------------------------------------------------------------------------- #
# Supplied tier loader
# --------------------------------------------------------------------------- #

def _measured_csv(tmp, rows=None):
    import csv as _csv
    import os as _os
    path = _os.path.join(tmp, "measured.csv")
    good = "ACGTACGTACGTACGTACGT"
    rows = rows or [("GRRCR", "GTAA", good, 812.5), ("ADRRK", "GTAT", good, 640.0),
                    ("NSMEK", "GTAA", good, 3.2), ("SWEAR", "GTAC", good, 410.0)]
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = _csv.writer(fh)
        w.writerow(["variant", "pam", "spacer", "enrichment"])
        for r in rows:
            w.writerow(list(r))
    return path


def test_supplied_loader_lands_rows_in_the_supplied_tier_only():
    from enigma_engine.biosupplied import ColumnMap, load_supplied_activity
    with tempfile.TemporaryDirectory() as d:
        ds, rep = load_supplied_activity(
            _measured_csv(d),
            ColumnMap(activity="enrichment", pam="pam", variant="variant",
                      protospacer="spacer"),
            scale="log10_then_minmax")
    assert rep.accepted == 4 and rep.refused == 0
    assert all(r.tier == Tier.SUPPLIED for r in ds)
    assert not any(r.tier == Tier.CURATED for r in ds)
    assert all(r.units == "measured_rescaled" for r in ds)


def test_supplied_loader_refuses_to_rescale_silently():
    """Measured values rarely arrive on 0-1; guessing the transform corrupts them."""
    from enigma_engine.biosupplied import ColumnMap, load_supplied_activity
    with tempfile.TemporaryDirectory() as d:
        path = _measured_csv(d)
        with pytest.raises(ValueError, match=r"outside \[0, 1\]"):
            load_supplied_activity(path, ColumnMap(activity="enrichment"),
                                   scale="already_unit")
        with pytest.raises(ValueError, match="positive divisor"):
            load_supplied_activity(path, ColumnMap(activity="enrichment"), scale="divide")
        # rejected on entry, before a single row is read
        with pytest.raises(ValueError, match="scale must be one of"):
            load_supplied_activity(path, ColumnMap(activity="enrichment"), scale="vibes")


def test_supplied_loader_fails_loudly_on_a_mistyped_column():
    from enigma_engine.biosupplied import ColumnMap, load_supplied_activity
    with tempfile.TemporaryDirectory() as d:
        with pytest.raises(ValueError, match="columns absent"):
            load_supplied_activity(_measured_csv(d), ColumnMap(activity="enrichmnt"),
                                   scale="minmax")


def test_supplied_loader_keeps_the_raw_value_for_audit():
    from enigma_engine.biosupplied import ColumnMap, load_supplied_activity
    with tempfile.TemporaryDirectory() as d:
        ds, rep = load_supplied_activity(
            _measured_csv(d),
            ColumnMap(activity="enrichment", pam="pam", variant="variant",
                      protospacer="spacer"),
            scale="minmax")
    raws = sorted(float(r.meta["raw_activity"]) for r in ds)
    assert raws == [3.2, 410.0, 640.0, 812.5]
    assert rep.activity_range_in == (3.2, 812.5)
    assert rep.activity_range_out == (0.0, 1.0)


def test_supplied_loader_refuses_a_bad_row_and_keeps_the_rest():
    from enigma_engine.biosupplied import ColumnMap, load_supplied_activity
    good = "ACGTACGTACGTACGTACGT"
    rows = [("GRRCR", "GTAA", good, 812.5), ("BAD", "GTAA", "ACGTNNNN", 99.0),
            ("ADRRK", "GTAT", good, 640.0)]
    with tempfile.TemporaryDirectory() as d:
        ds, rep = load_supplied_activity(
            _measured_csv(d, rows),
            ColumnMap(activity="enrichment", pam="pam", variant="variant",
                      protospacer="spacer"),
            scale="minmax")
    assert rep.accepted == 2 and rep.refused == 1
    assert "non-ACGT" in rep.refusals[0][1]


def test_supplied_loader_expands_bare_residues_to_library_positions():
    from enigma_engine.biokernel import SLUGCAS9_LIBRARY_POSITIONS
    from enigma_engine.biosupplied import ColumnMap, load_supplied_activity
    with tempfile.TemporaryDirectory() as d:
        ds, _ = load_supplied_activity(
            _measured_csv(d),
            ColumnMap(activity="enrichment", pam="pam", variant="variant",
                      protospacer="spacer"),
            scale="minmax")
    tags = {r.variant for r in ds}
    assert any(f"G{SLUGCAS9_LIBRARY_POSITIONS[0]}" in t for t in tags)
    assert all(t.count("/") == len(SLUGCAS9_LIBRARY_POSITIONS) - 1 for t in tags)
