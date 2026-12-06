"""Tests for the addressable space, the atlas layers and the ingestion engine."""

import json
import math
import os
import tempfile

import pytest

from enigma_engine.bioatlas import (
    AA20,
    ATLAS_ALMANAC,
    ATLAS_CATALOG,
    ATLAS_LEXICON,
    NNK_CODONS,
    PAPER_CIRCUMFERENCE,
    WILDTYPE_STATE,
    Almanac,
    Axis,
    Catalog,
    Circumference,
    CombinatorialSpace,
    Constant,
    CoverageLedger,
    Lexicon,
    Term,
    Work,
    extended_library_space,
    library_space,
    nnk_codon_axis,
    protospacer_axis,
    residue_axis,
    translate_nnk,
    variant_pam_protospacer_space,
)
from enigma_engine.bioingest import (
    CallableAdapter,
    IngestRequest,
    IngestionEngine,
    LocalFastaAdapter,
    content_hash,
)


# --------------------------------------------------------------------------- #
# Alphabets
# --------------------------------------------------------------------------- #

def test_nnk_has_32_codons_with_one_stop():
    assert len(NNK_CODONS) == 32
    assert len(set(NNK_CODONS)) == 32
    assert all(c[2] in "GT" for c in NNK_CODONS)
    stops = [c for c in NNK_CODONS if translate_nnk(c) == "*"]
    assert stops == ["TAG"]


def test_nnk_covers_all_twenty_amino_acids():
    coded = {translate_nnk(c) for c in NNK_CODONS} - {"*"}
    assert coded == set(AA20)


def test_translate_refuses_a_non_nnk_codon():
    with pytest.raises(ValueError):
        translate_nnk("TAA")          # third base A is not in K


# --------------------------------------------------------------------------- #
# Axes
# --------------------------------------------------------------------------- #

def test_axis_size_is_radix_to_the_repeat():
    a = Axis("x", ("a", "b", "c"), repeat=4)
    assert a.radix == 3 and a.size == 81 and a.n_slots == 4


def test_axis_round_trips_every_index():
    a = Axis("x", ("a", "b", "c"), repeat=3)
    for i in range(a.size):
        assert a.encode(a.decode(i)) == i


def test_axis_rejects_duplicates_and_empty_states():
    with pytest.raises(ValueError):
        Axis("x", ("a", "a"))
    with pytest.raises(ValueError):
        Axis("x", ())
    with pytest.raises(ValueError):
        Axis("x", ("a",), repeat=0)


def test_axis_rejects_an_unknown_label():
    a = Axis("x", ("a", "b"), repeat=2)
    with pytest.raises(ValueError):
        a.encode(["a", "z"])
    with pytest.raises(ValueError):
        a.encode(["a"])
    with pytest.raises(IndexError):
        a.decode(99)


# --------------------------------------------------------------------------- #
# Spaces: exact cardinality
# --------------------------------------------------------------------------- #

def test_paper_space_sizes_are_exact():
    assert library_space("protein", with_pam=False).size == 20 ** 5 == 3_200_000
    assert library_space("dna", with_pam=False).size == 32 ** 5 == 33_554_432
    assert library_space("protein").size == 20 ** 5 * 4 == 12_800_000
    assert protospacer_axis(20).size == 4 ** 20 == 1_099_511_627_776
    assert variant_pam_protospacer_space().size == 20 ** 5 * 4 * 4 ** 20


def test_extended_space_is_exactly_33_to_the_33():
    sp = extended_library_space(33)
    assert sp.size == 33 ** 33
    assert sp.size == 129110040087761027839616029934664535539337183380513
    assert sp.n_slots == 33
    assert sp.axes[0].radix == 33
    assert WILDTYPE_STATE in sp.axes[0].states


def test_len_refuses_a_space_beyond_machine_int():
    assert len(library_space("protein")) == 12_800_000
    with pytest.raises(OverflowError):
        len(extended_library_space(33))


def test_space_rejects_duplicate_axis_names_and_emptiness():
    with pytest.raises(ValueError):
        CombinatorialSpace([residue_axis(), residue_axis()])
    with pytest.raises(ValueError):
        CombinatorialSpace([])


# --------------------------------------------------------------------------- #
# Spaces: addressing
# --------------------------------------------------------------------------- #

def test_address_round_trips_in_a_small_space():
    sp = library_space("protein")
    for i in (0, 1, 999, 12_799_999):
        assert sp.index_of(sp.address(i)) == i


def test_address_round_trips_in_the_33_to_33_space():
    """The point of exact big-int arithmetic: no precision loss at 1e50."""
    sp = extended_library_space(33)
    for i in (0, 1, sp.size // 7, sp.size // 3, sp.size - 1):
        assert sp.index_of(sp.address(i)) == i


def test_address_round_trips_in_the_1e19_space():
    sp = variant_pam_protospacer_space()
    for i in (0, 10 ** 12, sp.size // 2, sp.size - 1):
        assert sp.index_of(sp.address(i)) == i


def test_address_rejects_out_of_range_indices():
    sp = library_space("protein")
    for bad in (-1, sp.size, sp.size + 1):
        with pytest.raises(IndexError):
            sp.address(bad)


def test_address_returns_every_axis_in_order():
    sp = variant_pam_protospacer_space()
    cell = sp.address(12345678901234)
    assert list(cell) == ["residue", "pam_family", "protospacer"]
    assert len(cell["residue"]) == 5
    assert len(cell["protospacer"]) == 20
    assert cell["pam_family"][0] in ("NNAA", "NNAT", "NNAC", "NNAG")


def test_index_of_requires_all_axes():
    sp = variant_pam_protospacer_space()
    cell = sp.address(42)
    del cell["pam_family"]
    with pytest.raises(ValueError, match="missing axes"):
        sp.index_of(cell)


def test_flatten_is_stable_and_readable():
    sp = library_space("protein")
    key = sp.flatten(7)
    assert key.count("|") == 1
    assert key == sp.flatten(7)


# --------------------------------------------------------------------------- #
# Spaces: sampling and locality
# --------------------------------------------------------------------------- #

def test_random_indices_are_in_range_deterministic_and_spread():
    sp = extended_library_space(33)
    a = sp.random_indices(200, seed=1)
    b = sp.random_indices(200, seed=1)
    c = sp.random_indices(200, seed=2)
    assert a == b and a != c
    assert all(0 <= i < sp.size for i in a)
    assert len(set(a)) == 200          # collisions at 1e50 would be remarkable


def test_random_indices_work_in_a_small_space_too():
    sp = library_space("protein")
    idx = sp.random_indices(50, seed=0)
    assert all(0 <= i < sp.size for i in idx)


def test_stride_wraps_and_refuses_zero_step():
    sp = library_space("protein")
    walk = sp.stride(sp.size - 2, 3, 4)
    assert all(0 <= i < sp.size for i in walk)
    with pytest.raises(ValueError):
        sp.stride(0, 0, 5)


def test_hamming_ball_sizes_are_exact_for_a_uniform_space():
    sp = extended_library_space(33)
    # 33 slots of radix 33: radius 1 is 1 + 33*32
    assert sp.hamming_ball_size(0) == 1
    assert sp.hamming_ball_size(1) == 1 + 33 * 32 == 1057
    assert sp.hamming_ball_size(2) == 1 + 33 * 32 + math.comb(33, 2) * 32 ** 2
    assert sp.hamming_ball_size(33) == sp.size      # the whole space


def test_hamming_ball_handles_mixed_radices():
    sp = library_space("protein")          # 5 slots of radix 20, 1 of radix 4
    assert sp.hamming_ball_size(1) == 1 + 5 * 19 + 1 * 3
    assert sp.hamming_ball_size(6) == sp.size


def test_hamming_ball_refuses_negative_radius():
    with pytest.raises(ValueError):
        library_space("protein").hamming_ball_size(-1)


def test_neighbours_differ_in_at_most_radius_slots():
    sp = library_space("protein")
    centre = 123456
    base = sp.address(centre)
    got = list(sp.neighbours(centre, radius=1, limit=60))
    assert got and centre not in got
    for i in got:
        cell = sp.address(i)
        diffs = sum(
            1 for a in sp.axes for s in range(a.n_slots)
            if cell[a.name][s] != base[a.name][s]
        )
        assert diffs == 1


def test_neighbours_respect_the_limit_and_radius_floor():
    sp = extended_library_space(33)
    got = list(sp.neighbours(sp.size // 5, radius=2, limit=25))
    assert len(got) == 25
    with pytest.raises(ValueError):
        next(iter(sp.neighbours(0, radius=0)))


def test_radius_one_neighbourhood_is_complete_when_unbounded():
    sp = CombinatorialSpace([Axis("x", ("a", "b", "c"), repeat=3)])
    got = set(sp.neighbours(0, radius=1, limit=10_000))
    assert len(got) == sp.hamming_ball_size(1) - 1 == 6


# --------------------------------------------------------------------------- #
# Coverage honesty
# --------------------------------------------------------------------------- #

def test_coverage_calls_a_vanishing_fraction_what_it_is():
    sp = extended_library_space(33)
    cov = sp.coverage(10 ** 12)
    assert cov["enumerable"] is False
    assert "vanishing" in cov["verdict"]
    assert cov["fraction"] < 1e-37


def test_coverage_recognises_completeness_and_enumerability():
    sp = CombinatorialSpace([Axis("x", ("a", "b"), repeat=3)])      # 8 cells
    assert sp.coverage(8)["verdict"] == "complete"
    assert sp.coverage(8)["enumerable"] is True


def test_coverage_ledger_deduplicates_and_reports_truth():
    sp = library_space("protein")
    ledger = CoverageLedger()
    ledger.record(sp, [1, 2, 3, 3, 2])
    assert ledger.scored(sp.name) == 3
    rep = ledger.report()[sp.name]
    assert rep["scored"] == 3
    assert rep["size"] == sp.size
    assert rep["one_in"] == sp.size // 3


def test_coverage_ledger_rejects_an_out_of_range_index():
    sp = library_space("protein")
    with pytest.raises(IndexError):
        CoverageLedger().record(sp, [sp.size])


# --------------------------------------------------------------------------- #
# Lexicon
# --------------------------------------------------------------------------- #

def test_lexicon_resolves_synonyms_case_insensitively():
    assert ATLAS_LEXICON.resolve("Cpf1").term == "AsCas12a"
    assert ATLAS_LEXICON.resolve("cpf1").term == "AsCas12a"
    assert ATLAS_LEXICON.resolve("SpyCas9").term == "SpCas9"
    assert "protein language model" in ATLAS_LEXICON


def test_lexicon_reports_an_unknown_term_rather_than_guessing():
    out = ATLAS_LEXICON.define("Cas13d")
    assert "unknown term" in out


def test_lexicon_refuses_a_conflicting_synonym():
    lex = Lexicon([Term("A", "k", "d", ("x",))])
    with pytest.raises(ValueError):
        lex.add(Term("B", "k", "d", ("x",)))
    with pytest.raises(ValueError):
        lex.add(Term("A", "k", "other"))


def test_lexicon_covers_the_expected_kinds():
    kinds = set(ATLAS_LEXICON.kinds())
    assert {"nuclease", "editor", "method", "metric", "concept"} <= kinds
    assert len(ATLAS_LEXICON.by_kind("nuclease")) >= 6


# --------------------------------------------------------------------------- #
# Almanac
# --------------------------------------------------------------------------- #

def test_almanac_separates_reported_from_engine_choices():
    reported = {c.key for c in ATLAS_ALMANAC.by_kind("reported")}
    defaults = {c.key for c in ATLAS_ALMANAC.by_kind("engine_default")}
    assert "slugcas9.variants_scored" in reported
    assert "kernel.default_state_dim" in defaults
    assert reported.isdisjoint(defaults)


def test_almanac_holds_the_key_transcribed_numbers():
    assert ATLAS_ALMANAC.value("slugcas9.variants_scored") == 114_277
    assert ATLAS_ALMANAC.value("base_edit.window") == (4, 8)
    assert ATLAS_ALMANAC.value("lru.r_min") == 0.4
    assert ATLAS_ALMANAC.value("lru.r_max") == 0.9
    assert ATLAS_ALMANAC.value("space.extended_33x33") == 33 ** 33
    assert ATLAS_ALMANAC.value("nnk.stop_codons") == 1


def test_almanac_cites_a_source_for_every_reported_constant():
    for c in ATLAS_ALMANAC.by_kind("reported"):
        assert c.source and c.source != "engine"
        assert "10.1038" not in c.key


def test_almanac_detection_constants_agree_with_the_record_tier():
    from enigma_engine.biodata import curated_detection_records
    by_lod = {r.lod_molar for r in curated_detection_records()}
    for key in ("detection.mir21_autocatalytic_lod", "detection.dsdna_rpa_lod",
                "detection.mir21_direct_lod"):
        assert any(math.isclose(ATLAS_ALMANAC.value(key), v, rel_tol=1e-9) for v in by_lod)


def test_almanac_refuses_duplicates_and_unknown_kinds():
    a = Almanac([Constant("k", 1, "", "reported", "s")])
    with pytest.raises(ValueError):
        a.add(Constant("k", 2, "", "reported", "s"))
    with pytest.raises(ValueError):
        a.add(Constant("j", 2, "", "rumour", "s"))
    with pytest.raises(KeyError):
        a.get("missing")


# --------------------------------------------------------------------------- #
# Catalog
# --------------------------------------------------------------------------- #

def test_catalog_holds_all_five_source_works():
    assert len(ATLAS_CATALOG) == 5
    assert any("s41467-026-79035-1" in k for k in ATLAS_CATALOG.keys())


def test_catalog_marks_the_preprint_as_not_peer_reviewed():
    preprints = [ATLAS_CATALOG.get(k) for k in ATLAS_CATALOG.keys()
                 if not ATLAS_CATALOG.get(k).peer_reviewed]
    assert len(preprints) == 1
    assert "arXiv" in preprints[0].venue


def test_catalog_cross_references_subject_terms():
    hits = ATLAS_CATALOG.cross_reference("off-target prediction")
    assert hits and all("off-target prediction" in w.subject_terms for w in hits)
    assert ATLAS_CATALOG.cross_reference("nothing filed here") == []


def test_catalog_traces_a_contribution_to_its_work():
    hits = ATLAS_CATALOG.provenance_of("ring initialization")
    assert hits and "orvieto" in hits[0][0]
    window = ATLAS_CATALOG.provenance_of("activity window")
    assert window and "zheng" in window[0][0]


def test_catalog_citation_renders_and_refuses_unknown_keys():
    key = [k for k in ATLAS_CATALOG.keys() if "cheng" in k][0]
    cit = ATLAS_CATALOG.citation(key)
    assert "2026" in cit and "doi:" in cit
    with pytest.raises(KeyError):
        ATLAS_CATALOG.get("nobody2099")


# --------------------------------------------------------------------------- #
# Circumference
# --------------------------------------------------------------------------- #

def test_circumference_admits_declared_members():
    assert PAPER_CIRCUMFERENCE.check("nuclease", "SlugCas9-GRRCR")
    assert PAPER_CIRCUMFERENCE.check("analyte_class", "miRNA")
    assert PAPER_CIRCUMFERENCE.check("gene_symbol", "TERT")
    assert PAPER_CIRCUMFERENCE.check("assembly", "GRCh38")


def test_circumference_refuses_outside_members_with_a_reason():
    v = PAPER_CIRCUMFERENCE.check("nuclease", "Cas13d")
    assert not v and "not among" in v.reason
    g = PAPER_CIRCUMFERENCE.check("gene_symbol", "BRCA1")
    assert not g and "declared gene_symbol" in g.reason


def test_circumference_refuses_excluded_kinds_by_policy():
    for kind in ("wet_lab_protocol", "clinical_dosing", "patient_data",
                 "delivery_vehicle", "non_human_genome"):
        v = PAPER_CIRCUMFERENCE.check(kind, "anything")
        assert not v and "outside this circumference" in v.reason


def test_circumference_refuses_an_unknown_kind():
    v = PAPER_CIRCUMFERENCE.check("favourite_colour", "blue")
    assert not v and "unknown kind" in v.reason


def test_every_circumference_kind_declares_its_provenance():
    assert PAPER_CIRCUMFERENCE.undeclared_kinds() == []
    assert "not from the source papers" in PAPER_CIRCUMFERENCE.kind_source("gene_symbol")
    assert "cheng2026" in PAPER_CIRCUMFERENCE.kind_source("nuclease")


def test_circumference_rejects_provenance_for_an_unknown_kind():
    with pytest.raises(ValueError):
        Circumference("c", {"a": ("x",)}, {}, kind_sources={"b": "s"})


def test_circumference_verdict_is_truthy_and_falsy():
    assert bool(PAPER_CIRCUMFERENCE.check("editor_class", "ABE")) is True
    assert bool(PAPER_CIRCUMFERENCE.check("editor_class", "XYZ")) is False


# --------------------------------------------------------------------------- #
# Ingestion engine
# --------------------------------------------------------------------------- #

def _fasta(tmp: str) -> str:
    path = os.path.join(tmp, "ref.fasta")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(">TERT|ENSG00000164362|ENST00000310581|GRCh38|cds|source=Ensembl\n")
        fh.write("ACGTACGTAC\nGTACGTACGT\n")
        fh.write(">TP53|ENSG00000141510|ENST00000269305|GRCh38|cds|source=Ensembl\n")
        fh.write("TTTTGGGGCC\n")
    return path


def test_content_hash_ignores_key_order_and_whitespace():
    a = content_hash({"x": 1, "y": [1, 2]})
    b = content_hash({"y": [1, 2], "x": 1})
    assert a == b
    assert a != content_hash({"x": 2, "y": [1, 2]})


def test_local_fasta_adapter_parses_header_provenance():
    with tempfile.TemporaryDirectory() as d:
        rows = LocalFastaAdapter(path=_fasta(d)).fetch(
            IngestRequest("local_fasta", "gene_symbol", "TERT"))
    assert len(rows) == 1
    assert rows[0]["gene_id"] == "ENSG00000164362"
    assert rows[0]["assembly"] == "GRCh38"
    assert rows[0]["length"] == 20


def test_local_fasta_adapter_returns_nothing_for_an_absent_symbol():
    with tempfile.TemporaryDirectory() as d:
        assert LocalFastaAdapter(path=_fasta(d)).fetch(
            IngestRequest("local_fasta", "gene_symbol", "SIRT1")) == []


def test_engine_honours_the_item_budget_then_resumes():
    with tempfile.TemporaryDirectory() as d:
        eng = IngestionEngine(os.path.join(d, "l.jsonl"))
        eng.register(LocalFastaAdapter(path=_fasta(d)))
        eng.enqueue([IngestRequest("local_fasta", "gene_symbol", g)
                     for g in ("TERT", "TP53")])
        r1 = eng.run(max_items=1)
        assert r1.ingested == 1 and r1.remaining == 1
        assert r1.stopped_because == "item budget"
        r2 = eng.run(max_items=10)
        assert r2.ingested == 1 and r2.remaining == 0


def test_engine_honours_the_time_budget():
    with tempfile.TemporaryDirectory() as d:
        eng = IngestionEngine(os.path.join(d, "l.jsonl"), enforce_circumference=False)
        eng.register(CallableAdapter("slow", "test:slow", ("gene_symbol",),
                                     lambda req: [{"v": req.value}]))
        eng.enqueue([IngestRequest("slow", "gene_symbol", f"g{i}") for i in range(20)])
        clock = iter([0.0] + [float(i) for i in range(1, 200)])
        r = eng.run(max_items=100, max_seconds=3.0, now=lambda: next(clock),
                    sleep=lambda s: None)
        assert r.stopped_because == "time budget"
        assert r.remaining > 0


def test_engine_is_idempotent_across_fresh_instances():
    with tempfile.TemporaryDirectory() as d:
        led, fa = os.path.join(d, "l.jsonl"), _fasta(d)
        genes = [IngestRequest("local_fasta", "gene_symbol", g) for g in ("TERT", "TP53")]
        e1 = IngestionEngine(led); e1.register(LocalFastaAdapter(path=fa))
        e1.enqueue(genes); e1.run(max_items=10)

        e2 = IngestionEngine(led); e2.register(LocalFastaAdapter(path=fa))
        assert e2.enqueue(genes) == 0              # replay knows they are done
        assert e2.enqueue(genes, skip_done=False) == 2
        r = e2.run(max_items=10)
        assert r.ingested == 0 and r.duplicates == 2


def test_engine_enforces_the_circumference_and_records_refusals():
    with tempfile.TemporaryDirectory() as d:
        eng = IngestionEngine(os.path.join(d, "l.jsonl"))
        eng.register(LocalFastaAdapter(path=_fasta(d)))
        eng.enqueue([IngestRequest("local_fasta", "gene_symbol", "BRCA1")])
        r = eng.run(max_items=10)
        assert r.refused == 1 and r.ingested == 0
        assert "declared gene_symbol" in r.refusals[0][1]
        assert eng.status()["ledger_counts"]["refused"] == 1


def test_engine_survives_an_adapter_that_raises():
    with tempfile.TemporaryDirectory() as d:
        eng = IngestionEngine(os.path.join(d, "l.jsonl"), enforce_circumference=False)

        def boom(req):
            if req.value == "bad":
                raise RuntimeError("source unavailable")
            return [{"v": req.value}]

        eng.register(CallableAdapter("flaky", "test:flaky", ("gene_symbol",), boom))
        eng.enqueue([IngestRequest("flaky", "gene_symbol", v)
                     for v in ("good", "bad", "also_good")])
        r = eng.run(max_items=10)
        assert r.failed == 1 and r.ingested == 2
        assert "source unavailable" in r.failures[0][1]


def test_ledger_survives_a_truncated_final_line():
    with tempfile.TemporaryDirectory() as d:
        led, fa = os.path.join(d, "l.jsonl"), _fasta(d)
        e1 = IngestionEngine(led); e1.register(LocalFastaAdapter(path=fa))
        e1.enqueue([IngestRequest("local_fasta", "gene_symbol", "TERT")])
        e1.run(max_items=10)
        with open(led, "a", encoding="utf-8") as fh:
            fh.write('{"type": "item", "content_sha256": "tru')   # crash mid-write
        e2 = IngestionEngine(led); e2.register(LocalFastaAdapter(path=fa))
        assert len(e2.items()) == 1
        assert e2.enqueue([IngestRequest("local_fasta", "gene_symbol", "TERT")]) == 0


def test_engine_rate_limit_sleeps_between_calls_to_one_source():
    with tempfile.TemporaryDirectory() as d:
        eng = IngestionEngine(os.path.join(d, "l.jsonl"), enforce_circumference=False)
        eng.register(CallableAdapter("rl", "test:rl", ("gene_symbol",),
                                     lambda req: [{"v": req.value}], min_interval_s=0.5))
        eng.enqueue([IngestRequest("rl", "gene_symbol", f"g{i}") for i in range(3)])
        slept = []
        ticks = iter([float(i) * 0.01 for i in range(100)])
        eng.run(max_items=3, max_seconds=99, now=lambda: next(ticks),
                sleep=slept.append)
        assert len(slept) >= 2 and all(s > 0 for s in slept)


def test_engine_rejects_unknown_adapters_and_negative_budgets():
    with tempfile.TemporaryDirectory() as d:
        eng = IngestionEngine(os.path.join(d, "l.jsonl"))
        with pytest.raises(KeyError):
            eng.enqueue([IngestRequest("nope", "gene_symbol", "TERT")])
        with pytest.raises(ValueError):
            eng.run(max_items=-1)
        eng.register(LocalFastaAdapter(path=_fasta(d)))
        with pytest.raises(ValueError):
            eng.register(LocalFastaAdapter(path=_fasta(d)))


def test_engine_recovers_sequences_for_off_target_substrate():
    with tempfile.TemporaryDirectory() as d:
        eng = IngestionEngine(os.path.join(d, "l.jsonl"))
        eng.register(LocalFastaAdapter(path=_fasta(d)))
        eng.enqueue([IngestRequest("local_fasta", "gene_symbol", g)
                     for g in ("TERT", "TP53")])
        eng.run(max_items=10)
        seqs = eng.sequences()
    assert set(seqs) == {"TERT", "TP53"}
    assert len(seqs["TERT"]) == 20


def test_ledger_is_append_only_json_lines():
    with tempfile.TemporaryDirectory() as d:
        led = os.path.join(d, "l.jsonl")
        eng = IngestionEngine(led)
        eng.register(LocalFastaAdapter(path=_fasta(d)))
        eng.enqueue([IngestRequest("local_fasta", "gene_symbol", "TERT")])
        eng.run(max_items=10)
        first = open(led, encoding="utf-8").read()
        eng.enqueue([IngestRequest("local_fasta", "gene_symbol", "TP53")])
        eng.run(max_items=10)
        second = open(led, encoding="utf-8").read()
    assert second.startswith(first)        # nothing earlier was rewritten
    for line in second.strip().split("\n"):
        assert json.loads(line)["type"] in {"item", "run_start", "run_end",
                                            "refused", "failed"}


def test_status_reports_runs_and_scope():
    with tempfile.TemporaryDirectory() as d:
        eng = IngestionEngine(os.path.join(d, "l.jsonl"))
        eng.register(LocalFastaAdapter(path=_fasta(d)))
        eng.enqueue([IngestRequest("local_fasta", "gene_symbol", "TERT")])
        eng.run(max_items=10)
        st = eng.status()
    assert st["unique_items"] == 1
    assert st["completed_runs"] == 1
    assert st["enforcing_circumference"] is True
    assert st["circumference"] == PAPER_CIRCUMFERENCE.name


# --------------------------------------------------------------------------- #
# Frontier / catalog coherence
# --------------------------------------------------------------------------- #

def test_every_frontier_term_is_a_catalog_subject_heading():
    """The ingestion frontier may not drift past the catalogued papers' own ground.

    AGENTS.md and HANDOFF.md both claim the 20 literature_subject terms are the
    catalog's own subject headings. That claim held only because someone kept it
    true by hand, and hand-kept claims in this repo have now failed twice. The
    frontier decides what an unattended weekly task will go and fetch, so it is
    the last place to rely on care.
    """
    terms = set(PAPER_CIRCUMFERENCE.members("literature_subject"))
    headings = set(ATLAS_CATALOG.subject_terms())
    stray = sorted(terms - headings)
    assert not stray, (
        "these frontier terms are not subject headings of any catalogued work, "
        f"so ingestion could reach past the papers: {stray}")


def test_the_frontier_is_deliberately_narrower_than_the_catalog():
    """Not every heading is a frontier term, and the gap is a choice.

    Eight headings are held back: the generic machine-learning vocabulary, which
    would pull in the whole field; a bare 'pam', which is too broad to bound a
    search; and 'long range arena' and 'recurrent neural network', which belong
    to the sequence-model paper's benchmark rather than to any biology. If this
    test fails because the sets now match, check that a term was added to the
    frontier on purpose and not by reflex.
    """
    terms = set(PAPER_CIRCUMFERENCE.members("literature_subject"))
    headings = set(ATLAS_CATALOG.subject_terms())
    held_back = headings - terms
    assert held_back, "the frontier now covers every heading; was that intended?"
    assert {"machine learning", "deep learning", "artificial intelligence"} <= held_back
    assert "pam" in held_back


def test_frontier_provenance_is_declared():
    source = PAPER_CIRCUMFERENCE.kind_source("literature_subject")
    assert "catalog" in source.lower()
