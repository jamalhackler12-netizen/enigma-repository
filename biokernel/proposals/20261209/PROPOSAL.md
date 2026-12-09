# Harvest proposal — 2026-12-09

Branch: `harvester/proposal-20261209`. Draft for human review. Nothing here writes to `ledger/`.

## 1. Gaps read from biokernel/HANDOFF.json

Read, not assumed (`registry_counts`, `registry_curated_absent_by_design`,
`registry_empty_by_design`, `ingestion.growing_frontier`). No count is copied
into any command below; `ingest_runner.py` is the sole entry point and the
engine owns dedup, budget and circumference checks.

- `off_target`: curated tier absent by design — simulated seed-penalty rows only.
- `prime_edit`: empty by design — the PE2-over-PE1 ratio is not an efficiency.
- `base_edit`: curated rows from one work; simulated rows dominate.
- Growing frontier: `literature_subject`. No term is widened here; all four
  request values below are already in `circumference.kinds.literature_subject`.

## 2. Candidate works (bibliographic catalogue only, tier: curated-source metadata)

| subject | DOI | venue / year | accession | basis |
|---|---|---|---|---|
| off-target prediction | 10.1038/nmeth.4278 | Nature Methods 2017 | — | CIRCLE-seq assay paper; tool-returned via PubMed 28459458 |
| base editing | 10.1038/s41467-025-65200-5 | Nature Communications 2025 | SRA PRJNA1321836 (also CNGB CNP0001031) | data-availability statement on the article page; abstract states ~20,000 gRNAs generated (curated, author-stated) |
| guide rna design | 10.1038/s41467-025-59947-0 | Nature Communications 2025 | — | article page fetched; accession not captured in this session |
| prime editing | 10.1038/s41587-022-01613-7 | Nature Biotechnology (PMID 36646933) | — | search-returned record; article page fetch failed this session |

Caveats, stated rather than filled:
- The ~20,000 gRNA figure is **curated** (author-stated in the abstract); it is
  not a count of rows this repo holds, and must not be entered as one.
- Author lists, exact issue/page data and the two missing accessions were not
  fully returned this session and are **omitted**, not guessed.
- Ingesting the CIRCLE-seq record catalogues a *paper*. It does not create a
  curated off-target tier; real calls would arrive as a **supplied** tier from
  the operator's own call set. The simulated mismatch score stays non-off-target.
- The prime-editing record is likewise bibliographic. No efficiency value is
  derived from it, and `prime_edit` stays empty by design until the operator
  supplies measured rows.
- In-silico scope only: no protocol, reagent or dose appears in any payload.

## 3. Proposed ingestion (for a human to run, in a session that owns the ledger)

```bash
cd biokernel
python -m pytest tests/ -q
python3 ingest_runner.py status
python3 ingest_runner.py ingest --json proposals/20261209/records.json --kind literature_subject
python3 ingest_runner.py status
python3 make_handoff.py
```

If the circumference refuses a value, report the refusal and its reason; do not
widen the term and do not pass `enforce_circumference=False`.

## 4. Expected outcome

Up to four `item` lines keyed by `content_sha256`. Dedup may make this a quiet
run; a quiet run is reported in one sentence and not padded.
