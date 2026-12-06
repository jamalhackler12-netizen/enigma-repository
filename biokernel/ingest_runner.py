#!/usr/bin/env python3
"""Entry point for one bounded ingestion run.

Called by a scheduled task. Does three things and reports: expands nothing by
itself, ingests whatever has been handed to it, and prints status. Fetching is
the caller's job -- see PrefetchedAdapter -- so this script needs no network and
cannot widen the circumference on its own.

    python3 ingest_runner.py status
    python3 ingest_runner.py sequences
    python3 ingest_runner.py ingest --json records.json --kind literature_subject

The JSON file maps a request value to a list of payload objects:

    {"slugcas9": [{"doi": "...", "title": "...", "year": 2026}], ...}
"""

import argparse
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from enigma_engine.bioingest import (            # noqa: E402
    IngestionEngine, IngestRequest, LocalFastaAdapter, PrefetchedAdapter,
)

LEDGER = os.path.join(HERE, "ledger", "ingest.jsonl")
FASTA = os.path.join(HERE, "enigma_engine", "assets", "hallmark_cds_grch38.fasta")


def engine() -> IngestionEngine:
    eng = IngestionEngine(LEDGER)
    if os.path.exists(FASTA):
        eng.register(LocalFastaAdapter(path=FASTA))
    return eng


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("op", choices=["status", "ingest", "sequences", "seed"])
    ap.add_argument("--json", default=None, help="records file for ingest")
    ap.add_argument("--kind", default="literature_subject")
    ap.add_argument("--max-items", type=int, default=200)
    ap.add_argument("--max-seconds", type=float, default=120.0)
    args = ap.parse_args()

    eng = engine()

    if args.op == "status":
        print(json.dumps(eng.status(), indent=1, default=str))
        return 0

    if args.op == "sequences":
        print(json.dumps({k: len(v) for k, v in eng.sequences().items()}, indent=1))
        return 0

    if args.op == "seed":
        genes = ["TERT", "CDKN2A", "TP53", "SIRT1", "FOXO3", "LMNA",
                 "ATM", "MTOR", "KL", "IGF1R", "NFE2L2", "PRKAA1"]
        eng.enqueue([IngestRequest("local_fasta", "gene_symbol", g) for g in genes])
        res = eng.run(max_items=args.max_items, max_seconds=args.max_seconds)
        print(json.dumps(res.as_dict(), indent=1, default=str))
        return 0

    if not args.json or not os.path.exists(args.json):
        print(f"ingest needs --json pointing at a records file; got {args.json!r}",
              file=sys.stderr)
        return 2
    with open(args.json, encoding="utf-8") as fh:
        records = json.load(fh)
    if not isinstance(records, dict):
        print("records file must be an object mapping value -> [payload, ...]",
              file=sys.stderr)
        return 2

    eng.register(PrefetchedAdapter(records={k: list(v) for k, v in records.items()}))
    eng.enqueue([IngestRequest("prefetched", args.kind, k) for k in records],
                skip_done=False)
    res = eng.run(max_items=args.max_items, max_seconds=args.max_seconds)
    print(json.dumps(res.as_dict(), indent=1, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
