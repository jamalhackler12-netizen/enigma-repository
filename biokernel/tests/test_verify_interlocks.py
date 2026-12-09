"""Tests for tools_verify_interlocks.py, the live interlock verifier.

These assert the *shape and cleanliness* of the checks, never a hardcoded
headline count from HANDOFF.json: the counts are read from the manifest and
compared, so the manifest stays the single source of truth.
"""

import importlib.util
import json
import os

import pytest

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TOOL = os.path.join(HERE, "tools_verify_interlocks.py")


def _load():
    spec = importlib.util.spec_from_file_location("tools_verify_interlocks", TOOL)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def tool():
    return _load()


@pytest.fixture(scope="module")
def manifest():
    with open(os.path.join(HERE, "HANDOFF.json"), encoding="utf-8") as fh:
        return json.load(fh)


def test_genome_validation_is_clean(tool):
    r = tool.verify_genome_validation()
    assert r["warnings"] == 0
    assert r["dropped_lines"] == 0
    assert r["cds_lengths_divisible_by_three"] is True
    assert r["non_acgt_characters"] == {}


def test_genome_validation_matches_manifest(tool, manifest):
    r = tool.verify_genome_validation()
    reported = manifest["interlock"]["genome_py_validation"]
    assert r["records"] == reported["records"]
    assert r["bases"] == reported["bases"]
    assert r["warnings"] == reported["warnings"]
    assert r["dropped_lines"] == reported["dropped_lines"]


def test_fasta_genbank_and_index_agree(tool):
    r = tool.verify_genome_validation()
    assert r["genbank_records"] == r["records"]
    assert r["genbank_length_disagreements"] == []
    assert r["gene_index_length_disagreements"] == []
    assert r["header_length_mismatches"] == []


def test_declared_coding_covers_every_record(tool):
    r = tool.verify_genome_validation()
    ev = r["declared_coding_evidence"]
    assert ev["cds_features_in_genbank"] == r["records"]
    assert ev["records_with_CDS_keyword"] == r["records"]


def test_orf_character_is_not_consumed(tool, manifest):
    assert tool.verify_genome_validation()["orf_character_consumed_here"] is False
    assert manifest["interlock"]["orf_character_consumed_here"] is False


def test_no_actionable_protocol_prose(tool):
    r = tool.verify_canary_and_credential_scan()
    assert r["prose_canary_hits"] == 0, r["prose_canary_detail_actionable"]


def test_no_credentials_in_tree_or_history(tool):
    r = tool.verify_canary_and_credential_scan()
    assert r["credential_findings"] == 0, r["credential_detail"]


def test_scan_actually_covered_something(tool):
    r = tool.verify_canary_and_credential_scan()
    assert r["tree_files_scanned"] > 0
    assert r["history_blobs_scanned"] > 0
    assert r["canaries_checked"] == len(tool.PROSE_CANARIES)


def test_negation_downgrades_only_in_prohibition_context(tool):
    text = "Never add a wet-lab protocol here.\nwet-lab protocol step one"
    import re
    m = re.search(r"wet-lab protocol", text)
    assert tool._classify(text, m) == "prohibition_context"
    m2 = list(re.finditer(r"wet-lab protocol", text))[1]
    assert tool._classify(text, m2) == "actionable"
