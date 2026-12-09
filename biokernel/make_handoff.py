#!/usr/bin/env python3
"""Generate HANDOFF.json: the machine-readable state of the bio kernel.

Every number here is computed from the live code and the ledger on disk, not
transcribed. Regenerate it after any change; a stale manifest is worse than no
manifest, so it carries its own generation timestamp and the commit-independent
checksums of the assets it describes.

This file is the handoff surface between the BioKernel dataset and any agent
that needs to observe it -- the Enigma Liaison in particular. It is metadata
about the data: tier counts, scales, cardinalities, scope, ledger state. It
contains no credentials and no sequence payloads.
"""

import hashlib
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from enigma_engine import biodata, biokernel, bioatlas          # noqa: E402
from enigma_engine.bioingest import IngestionEngine             # noqa: E402

LEDGER = os.path.join(HERE, "ledger", "ingest.jsonl")

# The manifest is read by other agents and diffed in CI, so it must not carry
# whoever's checkout it happened to be generated in. The engine's status()
# reports the absolute ledger path it opened, which is correct for the engine
# and machine-specific for the manifest; it is normalized here, in the
# reporting layer, rather than in the engine.
REPO_ROOT = os.path.dirname(HERE)


def repo_relative(path):
    """Path relative to the repository root, with forward slashes.

    Falls back to a path relative to this package when the file sits outside
    the repository, and to the path as given when no relative form exists.
    """
    for base in (REPO_ROOT, HERE):
        try:
            rel = os.path.relpath(os.path.abspath(path), base)
        except ValueError:          # different drive on Windows
            continue
        if not rel.startswith(os.pardir):
            return rel.replace(os.sep, "/")
    return path


def normalized_status(eng):
    """eng.status() with the ledger path made repository-relative.

    Every other key, including ledger_bytes, the ledger_counts block and
    last_run, is passed through untouched; the field_contract keys that name
    them are unaffected.
    """
    status = dict(eng.status())
    if isinstance(status.get("ledger"), str):
        status["ledger"] = repo_relative(status["ledger"])
    return status


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    C = bioatlas.PAPER_CIRCUMFERENCE
    reg = biodata.build_registry(seed=0, n_off_target_guides=40, n_base_edits=400)
    hybrid = biokernel.build_hybrid(n_simulated=2000, seed=0)
    eng = IngestionEngine(LEDGER)

    spaces = {
        "5nnk_protein": bioatlas.library_space("protein", with_pam=False),
        "5nnk_dna": bioatlas.library_space("dna", with_pam=False),
        "5nnk_protein_x_pam": bioatlas.library_space("protein"),
        "variant_x_pam_x_protospacer": bioatlas.variant_pam_protospacer_space(),
        "extended_33pos_33state": bioatlas.extended_library_space(33),
    }

    assets = {}
    adir = os.path.join(HERE, "enigma_engine", "assets")
    for name in sorted(os.listdir(adir)):
        p = os.path.join(adir, name)
        if os.path.isfile(p):
            assets[name] = {"bytes": os.path.getsize(p), "sha256": sha256(p)}

    try:
        tests = subprocess.run([sys.executable, "-m", "pytest", "tests/", "-q",
                                "--no-header", "-p", "no:cacheprovider"],
                               cwd=HERE, capture_output=True, text=True, timeout=600)
        last = [l for l in tests.stdout.strip().split("\n") if l.strip()][-1]
        test_state = {"passed": "passed" in last and tests.returncode == 0,
                      "summary": last.strip()}
    except Exception as exc:
        test_state = {"passed": None, "summary": f"not run: {type(exc).__name__}: {exc}"}

    manifest = {
        "manifest_version": "1.0",
        "package": "enigma_engine biokernel",
        "package_version": "1.3.0",
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "notice": biokernel.SIMULATION_NOTICE,

        "schemas": {
            "nuclease_sequence_activity": {
                "module": "biokernel.py", "record": "SequenceActivityRecord",
                "scale": "relative_activity", "units": "unitless 0-1",
                "direction": "higher_is_better",
            },
            "off_target": {
                "module": "biodata.py", "record": "OffTargetRecord",
                "scale": "relative_activity", "units": "unitless 0-1",
                "direction": "higher_is_better",
                "curated_tier": "empty_by_design",
                "reason": biodata.NO_CURATED_NOTES["off_target"],
            },
            "base_edit": {
                "module": "biodata.py", "record": "BaseEditRecord",
                "scale": "edit_fraction", "units": "fraction",
                "direction": "higher_is_better",
                "window_protospacer_positions": list(biokernel.BASE_EDIT_WINDOW),
            },
            "prime_edit": {
                "module": "biodata.py", "record": "PrimeEditRecord",
                "scale": "edit_fraction", "units": "fraction",
                "direction": "higher_is_better",
                "curated_tier": "empty_by_design",
                "reason": biodata.NO_CURATED_NOTES["prime_edit"],
            },
            "detection": {
                "module": "biodata.py", "record": "DetectionRecord",
                "scale": "log10_molar_lod", "units": "log10 M",
                "direction": "lower_is_better",
                "curated_tier": "six_reported_limits_of_detection",
            },
        },

        "scales": {k: {"label": v.label, "units": v.units, "lo": v.lo, "hi": v.hi,
                       "direction": v.direction}
                   for k, v in biodata.SCALES.items()},
        "scale_policy": ("Collections on different scales are never pooled. "
                         "DatasetRegistry.assert_comparable() raises instead."),

        "tier_weights": dict(biokernel.TIER_WEIGHTS),
        "tier_policy": ("curated = transcribed from a paper; supplied = the operator's "
                        "own data; simulated = engine output. A number is reported with "
                        "the tier it came from."),

        "registry": reg.provenance(),
        "registry_counts": reg.counts(),
        "registry_empty_by_design": reg.summary()["empty_by_design"],
        # A collection can be populated and still have no curated tier. Both
        # keys are reported so neither absence can be missed.
        "registry_curated_absent_by_design": reg.summary()["curated_absent_by_design"],

        "hybrid_dataset": {
            "counts": hybrid.counts(),
            "provenance": hybrid.provenance(),
            "curated_conditioning": hybrid.has_curated_conditioning,
        },

        "spaces": {
            name: {
                "cells": str(sp.size),
                "cells_sci": f"{sp.size:.4E}",
                "slots": sp.n_slots,
                "addressable": True,
                "enumerable": sp.size <= 10 ** 9,
                "hamming_ball_r1": str(sp.hamming_ball_size(1)),
                "hamming_ball_r3": str(sp.hamming_ball_size(3)),
            }
            for name, sp in spaces.items()
        },
        "space_policy": ("Cardinality is not coverage. Spaces are addressed, never "
                         "stored. CoverageLedger reports the true fraction scored."),

        "circumference": {
            "name": C.name,
            "kinds": {k: list(C.members(k)) for k in C.kinds()},
            "counts": {k: len(C.members(k)) for k in C.kinds()},
            "kind_sources": {k: C.kind_source(k) for k in C.kinds()},
            "undeclared_kinds": C.undeclared_kinds(),
            "excluded": C.excluded_kinds(),
            "sources": list(C.sources),
        },

        "atlas": {
            "lexicon_terms": len(bioatlas.ATLAS_LEXICON),
            "lexicon_kinds": bioatlas.ATLAS_LEXICON.kinds(),
            "almanac_constants": len(bioatlas.ATLAS_ALMANAC),
            "almanac_by_kind": {
                kind: [c.key for c in bioatlas.ATLAS_ALMANAC.by_kind(kind)]
                for kind in ("reported", "structural", "derived", "engine_default")
            },
            "catalog_works": {
                k: {"citation": bioatlas.ATLAS_CATALOG.citation(k),
                    "peer_reviewed": bioatlas.ATLAS_CATALOG.get(k).peer_reviewed,
                    "taken": list(bioatlas.ATLAS_CATALOG.get(k).taken)}
                for k in bioatlas.ATLAS_CATALOG.keys()
            },
        },

        "ingestion": {
            # A fresh clone has no ledger at all, which reads identically to a
            # ledger that exists and holds nothing unless the two are separated.
            # The Engine session hit exactly this and reported "0 bytes, 0 items".
            "ledger_present_in_this_checkout": os.path.exists(LEDGER),
            "ledger_absent_is_expected_in_a_clone": True,
            "status": normalized_status(eng),
            "ledger_path_is_repo_relative": True,
            "sequence_lengths_bp": {k: len(v) for k, v in eng.sequences().items()},
            "total_real_bp": sum(len(v) for v in eng.sequences().values()),
            "growing_frontier": "literature_subject",
            "static_frontier": "gene_symbol (idempotent; re-running ingests nothing)",
            "ledger_policy": ("append-only JSON Lines; never edited, truncated or "
                              "reordered. The copy in this repo is a snapshot."),
        },

        # Field names a consumer would otherwise have to guess. The NDI session
        # lost two probes to exactly this: it looked for a tier size under
        # "rows" when it is reported as "n", and for a ledger key named
        # "content_hash" when it is "content_sha256". Publishing the contract is
        # cheaper than every consumer rediscovering it.
        "field_contract": {
            "version_source": "enigma_engine.__version__, or package_version here",
            "provenance_tier_size_key": "n",
            "provenance_shape": "{tier: {n, sources, mean_activity, pam_families}}",
            "registry_provenance_shape":
                "{collection: {n, scale, note, tiers, sources, value_range, direction}}",
            "ledger_line_types": ["item", "run_start", "run_end", "refused", "failed"],
            "ledger_record_key": "content_sha256",
            "ledger_dedup_note":
                "Only lines with type == 'item' are records. run_start and run_end "
                "are run markers and must not be counted as records.",
            "empty_collection_key": "registry_empty_by_design",
            "absent_curated_tier_key": "registry_curated_absent_by_design",
            "no_cli": "This package ships no __main__; there is no audit subcommand. "
                      "ingest_runner.py is the only entry point.",
        },

        "assets": assets,
        "tests": test_state,

        # Cross-checks run by the Engine session against this dataset. Recorded
        # as reported there and NOT verified here, which is why each line names
        # its origin. This dataset consumes no ORF-character verdict and
        # surfaces none, so there is nothing here to pin to an Engine version.
        "interlock": {
            "genome_py_validation": {
                "reported_by": "Engine session",
                "verified_here": False,
                "records": 12,
                "bases": 38775,
                "warnings": 0,
                "dropped_lines": 0,
                "cds_lengths_divisible_by_three": True,
                "engine_commit": "c973243",
                "note": "orf_character gained declared=; genome.declared_coding reads "
                        "a CDS feature or record keywords rather than the bases. "
                        "Before that commit the ORF heuristic asserted a "
                        "retrotransposon ORF for TERT, KL and IGF1R, because every "
                        "CDS record satisfies its premises by construction.",
            },
            "orf_character_consumed_here": False,
            "canary_and_credential_scan": {
                "reported_by": "Engine session",
                "verified_here": False,
                "prose_canary_hits": 0,
                "canaries_checked": 38,
                "credential_findings": 0,
                "scope": "tree and history",
            },
        },

        "open_seams": [
            "biokernel._engine_guide_score probes crispr.score_guide then "
            "crispr.guide_score; add your scorer's name to that tuple to use it.",
            "lateral.py and the HUD are untouched: rank_candidates, member_spread, "
            "Lexicon.define and Circumference.check are the natural hooks.",
            "12 CDS is not a genome: these sequences are design substrate, not a "
            "specificity search.",
        ],
    }

    out = os.path.join(HERE, "HANDOFF.json")
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(manifest, fh, indent=1, sort_keys=False, default=str)
        fh.write("\n")
    print(json.dumps({"written": out, "bytes": os.path.getsize(out),
                      "tests": test_state["summary"],
                      "ledger_items": manifest["ingestion"]["status"]["unique_items"],
                      "real_bp": manifest["ingestion"]["total_real_bp"]}, indent=1))


if __name__ == "__main__":
    main()
