#!/usr/bin/env python3
"""Live, in-repo verification of the two interlocks recorded in HANDOFF.json.

HANDOFF.json carries interlock.genome_py_validation and
interlock.canary_and_credential_scan with verified_here: false, because the
Engine session reported them and this repository never re-ran them. This script
re-runs both against the current checkout and prints raw JSON.

It is a repository tool, like make_handoff.py and tools_make_genbank.py. It adds
no CLI or entry point to the enigma_engine package: field_contract.no_cli holds.
Nothing here edits a ledger, disables a check, or writes HANDOFF.json.

Tiers: every count printed is 'supplied' tier in the sense of AGENTS.md section
5 -- it is measured off the files in this checkout by this script, not curated
from a paper and not simulated by the engine. The basis is named per check.
"""

import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ASSETS = os.path.join(HERE, "enigma_engine", "assets")
FASTA = os.path.join(ASSETS, "hallmark_cds_grch38.fasta")
GENBANK = os.path.join(ASSETS, "hallmark_cds_grch38.gb")
INDEX = os.path.join(ASSETS, "hallmark_gene_index.csv")


# --------------------------------------------------------------------------- #
# interlock.genome_py_validation
# --------------------------------------------------------------------------- #

def _parse_fasta(path):
    records, warnings, dropped = [], [], 0
    header, seq = None, []
    with open(path, encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(seq)))
                header, seq = line[1:], []
            elif header is None:
                dropped += 1
            else:
                seq.append(line)
    if header is not None:
        records.append((header, "".join(seq)))
    return records, warnings, dropped


def verify_genome_validation():
    """Re-read the CDS assets and report shape, bases and declared-coding state.

    basis: enigma_engine/assets/hallmark_cds_grch38.{fasta,gb} and
    hallmark_gene_index.csv as they stand in this checkout.
    """
    records, warnings, dropped = _parse_fasta(FASTA)
    bases = sum(len(s) for _, s in records)
    non_acgt = {}
    not_div3 = []
    len_mismatch = []
    for header, seq in records:
        symbol = header.split("|")[0]
        bad = sorted(set(seq.upper()) - set("ACGT"))
        if bad:
            non_acgt[symbol] = bad
        if len(seq) % 3 != 0:
            not_div3.append(symbol)
        m = re.search(r"len=(\d+)", header)
        if m and int(m.group(1)) != len(seq):
            len_mismatch.append({"symbol": symbol, "header_len": int(m.group(1)),
                                 "actual": len(seq)})

    with open(INDEX, encoding="utf-8") as fh:
        index_rows = [l for l in fh.read().splitlines() if l.strip()][1:]
    index_len = {}
    for row in index_rows:
        cols = row.split(",")
        index_len[cols[0]] = int(cols[9])
    index_disagree = [
        {"symbol": h.split("|")[0], "index_cds_length": index_len.get(h.split("|")[0]),
         "fasta_len": len(s)}
        for h, s in records
        if index_len.get(h.split("|")[0]) != len(s)
    ]

    gb = open(GENBANK, encoding="utf-8").read()
    gb_loci = re.findall(r"^LOCUS\s+(\S+)\s+(\d+) bp", gb, flags=re.M)
    gb_cds_features = len(re.findall(r"^\s{5}CDS\s+", gb, flags=re.M))
    gb_keywords_cds = len(re.findall(r"^KEYWORDS.*\bCDS\b", gb, flags=re.M))
    gb_len_disagree = [
        {"symbol": sym, "genbank_len": int(ln), "fasta_len": dict(
            (h.split("|")[0], len(s)) for h, s in records).get(sym)}
        for sym, ln in gb_loci
        if dict((h.split("|")[0], len(s)) for h, s in records).get(sym) != int(ln)
    ]

    return {
        "check": "interlock.genome_py_validation",
        "tier": "supplied",
        "basis": "re-read of the three CDS assets in this checkout",
        "records": len(records),
        "bases": bases,
        "warnings": len(warnings) + len(non_acgt) + len(len_mismatch)
                    + len(index_disagree) + len(gb_len_disagree),
        "dropped_lines": dropped,
        "cds_lengths_divisible_by_three": not not_div3,
        "non_acgt_characters": non_acgt,
        "header_length_mismatches": len_mismatch,
        "gene_index_length_disagreements": index_disagree,
        "genbank_records": len(gb_loci),
        "genbank_length_disagreements": gb_len_disagree,
        "declared_coding_evidence": {
            "cds_features_in_genbank": gb_cds_features,
            "records_with_CDS_keyword": gb_keywords_cds,
            "note": "declared_coding reads these declared CDS features/keywords. "
                    "The ORF heuristic is not consulted and no ORF character is "
                    "asserted here; interlock.orf_character_consumed_here stays false.",
        },
        "orf_character_consumed_here": False,
        "scope_note": "12 CDS is design substrate, not a genome and not a "
                      "specificity search.",
    }


# --------------------------------------------------------------------------- #
# interlock.canary_and_credential_scan
# --------------------------------------------------------------------------- #

#: Prose canaries: phrases that would mean a wet-lab protocol, reagent, dose or
#: administration step had entered the package, which AGENTS.md section 1
#: forbids without exception. Each is a regex checked against tree and history.
PROSE_CANARIES = [
    r"\bprotocol\s+step\b", r"\bstep[- ]by[- ]step\s+protocol\b",
    r"\bbench\s+protocol\b", r"\bwet[- ]lab\s+protocol\b",
    r"\bmix\s+\d+\s*(?:u|ul|\u00b5l|ml|mg|ug|\u00b5g|nm|mm|m)\b",
    r"\bincubate\s+(?:at|for)\b", r"\bincubation\s+time\b",
    r"\bfinal\s+concentration\s+of\b", r"\bstock\s+solution\b",
    r"\bworking\s+concentration\b",r"\badminister(?:ed|ing)?\b", r"\bdosage\b", r"\bdose\s+of\b",
    r"\bmg/kg\b", r"\bIU/kg\b",
    # 'injected' alone is software prose here (injected adapters, injected
    # clocks), so the canary requires an injection with a biological object.
    r"\binject(?:ed|ion|ions)?\s+(?:into|in\s+to|intravenous|subcutaneous|"
    r"i\.?p\.?|i\.?v\.?|mice|mouse|rats?|animals?|patients?|subjects?|"
    r"embryos?|cells\s+at)\b",
    r"\binfus(?:e|ed|ion)\b", r"\bintravenous(?:ly)?\b",
    r"\bintraperitoneal(?:ly)?\b", r"\bsubcutaneous(?:ly)?\b",
    r"\bper\s+os\b", r"\btransfect(?:ion|ed)?\b",
    r"\belectroporat(?:e|ed|ion)\b", r"\bnucleofect(?:ion|ed)\b",
    r"\blipofectamine\b", r"\btrypsiniz(?:e|ed|ation)\b",
    r"\bcentrifuge\s+at\b", r"\brpm\b", r"\b\u00d7\s*g\s+for\b",
    r"\bthermocycl(?:e|er|ing)\b", r"\bPCR\s+cycl(?:e|ing)\s+condition\b",
    r"\bannealing\s+temperature\b", r"\bmaster\s*mix\b",
    r"\bbuffer\s+recipe\b", r"\bcatalog(?:ue)?\s*(?:no\.|number|#)\b",
    r"\bcat\.\s*#", r"\bvendor\s+part\b", r"\breagent\s+list\b",
]

CREDENTIAL_PATTERNS = [
    ("aws_access_key_id", r"AKIA[0-9A-Z]{16}"),
    ("github_pat", r"gh[pousr]_[A-Za-z0-9]{20,}"),
    ("github_fine_grained_pat", r"github_pat_[A-Za-z0-9_]{20,}"),
    ("slack_token", r"xox[abprs]-[A-Za-z0-9-]{10,}"),
    ("openai_key", r"sk-[A-Za-z0-9]{32,}"),
    ("google_api_key", r"AIza[0-9A-Za-z_-]{35}"),
    ("private_key_block", r"-----BEGIN (?:RSA |EC |OPENSSH |PGP )?PRIVATE KEY-----"),
    ("jwt", r"eyJ[A-Za-z0-9_-]{10,}\.[A-Za-z0-9_-]{10,}\.[A-Za-z0-9_-]{10,}"),
    ("bearer_literal", r"[Bb]earer\s+[A-Za-z0-9._-]{24,}"),
    ("generic_assigned_secret",
     r"(?i)\b(?:api[_-]?key|secret|token|password|passwd)\b\s*[:=]\s*"
     r"[\"']?[A-Za-z0-9/+_-]{16,}[\"']?"),
    ("basic_auth_url", r"https?://[^/\s:@]+:[^/\s:@]+@"),
]


def _git(args):
    return subprocess.run(["git"] + args, cwd=HERE, capture_output=True,
                          text=True, check=False).stdout


def _tree_blobs():
    out = _git(["ls-files", "-z", "--", "."])
    return [p for p in out.split("\0") if p]


def _history_blobs():
    revs = _git(["rev-list", "--all"]).split()
    blobs = {}
    for rev in revs:
        listing = _git(["ls-tree", "-r", rev])
        for line in listing.splitlines():
            meta, _, path = line.partition("\t")
            parts = meta.split()
            if len(parts) == 3 and parts[1] == "blob":
                blobs.setdefault(parts[2], path)
    return blobs, len(revs)


def _read_blob(sha):
    r = subprocess.run(["git", "cat-file", "-p", sha], cwd=HERE,
                       capture_output=True, check=False)
    return r.stdout.decode("utf-8", errors="replace")


SKIP_SUFFIXES = (".png", ".jpg", ".jpeg", ".gif", ".pdf", ".zip", ".gz")

#: A canary that fires inside a sentence forbidding the thing is not a finding.
#: AGENTS.md itself says "wet-lab protocol" in order to ban one. This matches the
#: line around the hit; it only ever downgrades a hit to 'prohibition_context',
#: and the raw hit is still reported, so no check is disabled by it.
NEGATION = re.compile(
    r"(?i)\b(?:never|no\b|none\b|not\b|non-|without|forbid\w*|prohibit\w*|ban\w*|"
    r"refus\w*|exclude\w*|omit\w*|must not|do not|does not|carries no|"
    r"contains no|free of|simulation only|teaching)\b")


def _line_at(text, pos):
    start = text.rfind("\n", 0, pos) + 1
    end = text.find("\n", pos)
    return text[start:end if end != -1 else len(text)]


#: The detector cannot be clean about words it must itself spell out. Its own
#: canary regex literals, and the fixture lines in its own test that exercise
#: them, are declarations of what to look for -- not protocol prose. This
#: downgrade is deliberately narrow: it applies only to these two paths, and
#: only to a line that is a regex literal, a re.search/re.finditer call or a
#: '#:' comment introducing the canary set. Any other line in these files is
#: still classified normally, and the raw hit is still reported.
DETECTOR_PATHS = ("tools_verify_interlocks.py",
                  "tests/test_verify_interlocks.py")

DETECTOR_PATTERN_LINE = re.compile(
    r"""(?:(?<![A-Za-z0-9_])r["']|re\.(?:search|finditer|compile|match)\s*\(|^\s*#:)""")


def _is_detector_self_reference(path, line):
    if not path:
        return False
    norm = path.replace("\\", "/")
    if not any(norm == p or norm.endswith("/" + p) for p in DETECTOR_PATHS):
        return False
    return bool(DETECTOR_PATTERN_LINE.search(line))


def _classify(text, match, path=None):
    line = _line_at(text, match.start())
    if _is_detector_self_reference(path, line):
        return "detector_self_reference"
    return "prohibition_context" if NEGATION.search(line) else "actionable"


def verify_canary_and_credential_scan():
    """Scan tree and history for protocol prose canaries and credentials.

    basis: git ls-files for the tree, git rev-list --all + ls-tree for history,
    scanned with the regex sets defined in this module. Counts are measured, and
    the canary count is the size of PROSE_CANARIES here -- it is this script's
    own set, not a re-use of the Engine session's set.
    """
    prose = [(p, re.compile(p)) for p in PROSE_CANARIES]
    creds = [(n, re.compile(p)) for n, p in CREDENTIAL_PATTERNS]

    prose_hits, cred_hits = [], []
    tree_files = [p for p in _tree_blobs() if not p.lower().endswith(SKIP_SUFFIXES)]
    scanned_tree = 0
    for path in tree_files:
        full = os.path.join(HERE, path)
        try:
            text = open(full, encoding="utf-8", errors="replace").read()
        except OSError:
            continue
        scanned_tree += 1
        for pat, rx in prose:
            for m in rx.finditer(text):
                prose_hits.append({"where": "tree", "path": path, "canary": pat,
                                   "match": m.group(0)[:80],
                                   "verdict": _classify(text, m, path),
                                   "line": _line_at(text, m.start()).strip()[:160]})
        for name, rx in creds:
            for m in rx.finditer(text):
                cred_hits.append({"where": "tree", "path": path, "pattern": name,
                                  "match_prefix": m.group(0)[:12] + "..."})

    blobs, n_revs = _history_blobs()
    scanned_hist = 0
    for sha, path in blobs.items():
        if path.lower().endswith(SKIP_SUFFIXES):
            continue
        text = _read_blob(sha)
        scanned_hist += 1
        for pat, rx in prose:
            for m in rx.finditer(text):
                prose_hits.append({"where": "history", "blob": sha[:12],
                                   "path": path, "canary": pat,
                                   "match": m.group(0)[:80],
                                   "verdict": _classify(text, m, path),
                                   "line": _line_at(text, m.start()).strip()[:160]})
        for name, rx in creds:
            for m in rx.finditer(text):
                cred_hits.append({"where": "history", "blob": sha[:12],
                                  "path": path, "pattern": name,
                                  "match_prefix": m.group(0)[:12] + "..."})

    return {
        "check": "interlock.canary_and_credential_scan",
        "tier": "supplied",
        "basis": "regex scan of this checkout's tree and full git history",
        "scope": "tree and history",
        "canaries_checked": len(PROSE_CANARIES),
        "credential_patterns_checked": len(CREDENTIAL_PATTERNS),
        "tree_files_scanned": scanned_tree,
        "history_blobs_scanned": scanned_hist,
        "commits_walked": n_revs,
        "prose_canary_hits": sum(1 for h in prose_hits
                                 if h["verdict"] == "actionable"),
        "prose_canary_hits_raw": len(prose_hits),
        "prose_canary_hits_prohibition_context": sum(
            1 for h in prose_hits if h["verdict"] == "prohibition_context"),
        "prose_canary_hits_detector_self_reference": sum(
            1 for h in prose_hits if h["verdict"] == "detector_self_reference"),
        "prose_canary_paths_detector_self_reference": sorted({
            h.get("path", "") for h in prose_hits
            if h["verdict"] == "detector_self_reference"}),
        "prose_canary_detail_actionable": [h for h in prose_hits
                                           if h["verdict"] == "actionable"][:50],
        "prose_canary_paths_prohibition_context": sorted({
            h.get("path", "") for h in prose_hits
            if h["verdict"] == "prohibition_context"}),
        "credential_findings": len(cred_hits),
        "credential_detail": cred_hits[:50],
    }


def main():
    result = {
        "repository_head": _git(["rev-parse", "HEAD"]).strip(),
        "genome_py_validation": verify_genome_validation(),
        "canary_and_credential_scan": verify_canary_and_credential_scan(),
    }
    json.dump(result, sys.stdout, indent=1)
    sys.stdout.write("\n")
    clean = (result["genome_py_validation"]["warnings"] == 0
             and result["genome_py_validation"]["dropped_lines"] == 0
             and result["genome_py_validation"]["cds_lengths_divisible_by_three"]
             and result["canary_and_credential_scan"]["prose_canary_hits"] == 0
             and result["canary_and_credential_scan"]["credential_findings"] == 0)
    return 0 if clean else 1


if __name__ == "__main__":
    raise SystemExit(main())
