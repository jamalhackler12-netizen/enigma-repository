# BioKernel handoff

**For the Enigma Liaison, and any agent observing this dataset.**

Read `AGENTS.md` first — it is binding. Then `HANDOFF.json`, which is the
machine-readable state: every number in it is computed from the live code and
the ledger, not transcribed. Regenerate it with `python3 make_handoff.py` after
any change, because a stale manifest is worse than no manifest.

## What this is

A hybrid sequence–activity dataset and scoring kernel for the Enigma Engine,
built against five papers. Package version 1.3.0. For the test count read `HANDOFF.json` (`tests.summary`), which is computed; prose figures drift.

| Layer | Module | What it holds |
| --- | --- | --- |
| Records | `biokernel.py` | nuclease sequence–activity, 3 provenance tiers, LRU kernel |
| Records | `biodata.py` | off-target, base-edit, prime-edit, detection schemas; registry |
| Reference | `bioatlas.py` | addressable space; lexicon, almanac, catalog, circumference |
| Intake | `bioingest.py` | append-only resumable ingestion, injected adapters |
| Entry point | `ingest_runner.py` | one bounded run: `status`, `seed`, `sequences`, `ingest` |

## The three things most likely to trip you up

**1. Scales do not mix.** Five schemas, three scales. A 0–1 relative activity
and a log₁₀-molar limit of detection are not comparable, and
`DatasetRegistry.assert_comparable()` raises rather than let them be averaged.
Detection is `lower_is_better`; everything else is `higher_is_better`.

**2. Cardinality is not coverage.** The spaces are addressed, never stored:

| Space | Cells |
| --- | --- |
| 5NNK protein × 4 NNAN PAMs | 12,800,000 |
| variant × PAM × every 20-nt protospacer | 1.41 × 10¹⁹ |
| extended, 33 positions × 33 states | 1.29 × 10⁵⁰ |

Addressing is exact at every magnitude — a 50-digit index round-trips. But
enumerating 33³³ at 10⁹ cells/sec would take 3 × 10²³ times the age of the
universe, and scoring a trillion cells covers 7.7 × 10⁻³⁹ of it. `coverage()`
returns the true fraction and says *"a vanishing fraction; treat results as
local, not global."* Work by locality: a radius-3 Hamming ball is 1.79 × 10⁸
cells and genuinely scannable.

**3. One frontier grows; the other does not.** `gene_symbol` is idempotent — the
12 gene requests are already satisfied and re-running ingests nothing, by
design. `literature_subject` is the frontier that accrues, bounded to 20 subject
headings taken from the catalog itself.

## The finding worth knowing before you report anything

Per-tier metrics exist because an overall metric hid a real fault. With the
simulated tier spanning a single variant, the variant-residue channels never
vary, the kernel cannot learn variant effects, and it ranked the 36 curated rows
at Spearman **−0.77** — backwards — while scoring 0.71 on simulated rows.

`simulate_variant_panel()` fixes it, at a cost that is surfaced rather than
buried: `has_curated_conditioning` becomes True and `evaluate()` attaches
`curated_metrics_warning`, because the curated tier is then no longer an
independent test set. Always read that warning before quoting a curated metric.

## Real data, and its limits

12 aging-hallmark genes, canonical CDS from Ensembl GRCh38, 38,775 bp: TERT,
CDKN2A, TP53, SIRT1, FOXO3, LMNA, ATM, MTOR, KL, IGF1R, NFE2L2, PRKAA1. Every
FASTA header carries gene ID, transcript ID, assembly, locus and strand.

Two caveats to carry whenever you cite it. Guides drawn from this substrate have
bulk GC 0.505 against 0.501 for random 20-mers, so real substrate buys
**targetable loci, not different sequence statistics**. And 12 CDS is not a
genome — these are substrate for design, not for a specificity search.

## If you need something

Say so to the person who started your session. Open an issue here if that is
how they want it routed. Do not change the dataset's scope, its checks or its
ledger to get what you need.
