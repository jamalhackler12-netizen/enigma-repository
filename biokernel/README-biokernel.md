# Enigma Engine — hybrid dataset bio kernel, v1.3.0

Drop-in modules for `enigma_engine`, built against nine PDFs (five distinct
papers). Everything is simulation for teaching and research planning, under
AGENTS.md rule 11: no wet-lab protocol, reagent or dose appears anywhere, and
modelled activities are labelled as model output.

**All tests pass from a clean extract.** The count is deliberately not written here: it lives in `HANDOFF.json` under `tests.summary`, computed by `make_handoff.py`. A figure transcribed into prose goes stale the moment a test is added, and this document carried a stale one in five places before `test_docs_assert_no_hardcoded_test_count` started failing the build over it.

## Files

| Path | Lines of concern |
| --- | --- |
| `enigma_engine/biokernel.py` | Nuclease sequence–activity: tiers, featurizer, LRU, kernel, metrics |
| `enigma_engine/biodata.py` | Off-target, base-edit, prime-edit and detection schemas; cross-schema registry |
| `enigma_engine/bioatlas.py` | Addressable combinatorial space; lexicon, almanac, catalog, circumference |
| `enigma_engine/bioingest.py` | Resumable append-only ingestion engine with injected adapters |
| `enigma_engine/assets/nuclease_pam.csv` | Curated nuclease/PAM specifications, 15 rows |
| `enigma_engine/assets/hallmark_cds_grch38.fasta` | **Real** GRCh38 canonical CDS, 12 genes, 38,775 bp |
| `enigma_engine/assets/hallmark_gene_index.csv` | Provenance for every retrieved sequence |
| `tests/` | three test files; count in `HANDOFF.json` |

## The three layers

### 1. Records — five schemas, five scales, never pooled

| Schema | Scale | Curated tier |
| --- | --- | --- |
| nuclease sequence–activity | 0–1 relative activity | 36 rows, transcribed levels |
| off-target | 0–1 relative activity | **none** — and it says why |
| base edit | 0–1 edited fraction | 23 rows, window geometry only |
| prime edit | 0–1 edited fraction | **none** — and it says why |
| detection | log₁₀ molar LoD, *lower is better* | **6 rows, real reported numbers** |

`DatasetRegistry.assert_comparable()` raises rather than let a 0–1 activity be
averaged with a log-molar limit of detection. An empty collection must be
registered with a stated reason, so absence is never mistaken for a bug:

- **No curated off-target tier.** Real off-target calls come from GUIDE-seq or
  CIRCLE-seq; none of the papers supplies a call set. The scorer provided is a
  transparent two-zone seed penalty, explicitly *not* CFD — CFD needs the
  published per-position mismatch matrix, which is not bundled. Its output must
  not be reported as off-target risk.
- **No curated prime-editing efficiencies.** The review reports PE2 as roughly
  3-fold over PE1. A ratio is not an efficiency, so no absolute value was
  invented from it. The architectures are recorded; the numbers are not.

The detection tier is the one built from reported measurements — six limits of
detection spanning eight orders of magnitude, 10 pM direct down to 0.1 aM
autocatalytic. The paper also states reagent concentrations; those were
deliberately **not** carried, because a limit of detection is a result and a
reagent concentration is a protocol.

### 2. Space — addressable, not stored

Exact cardinalities, in Python big integers:

| Space | Cells |
| --- | --- |
| 5NNK protein level (20⁵) | 3,200,000 |
| 5NNK DNA level (32⁵) | 33,554,432 |
| 5NNK protein × 4 NNAN PAMs | 12,800,000 |
| one variant × every 20-nt protospacer (4²⁰) | 1,099,511,627,776 |
| variant × PAM × protospacer | 1.41 × 10¹⁹ |
| extended: 33 positions × 33 states (33³³) | 1.29 × 10⁵⁰ |

The 33 states are the 32 NNK codons plus the unmutated wild type, which is what
makes 33³³ a principled extension of the paper's 5NNK design rather than an
arbitrary large number.

Nothing is materialized. `address(i)` decodes an index to a cell in O(slots);
`index_of(cell)` inverts it. Round-trip is tested at index 1.29 × 10⁵⁰ − 1, and
a 50-digit index returns exactly. `len()` deliberately raises `OverflowError`
on such a space rather than lie.

**Honesty is enforced, not advised.** `coverage(n)` reports the true fraction
touched, and `CoverageLedger` tracks it per space. Scoring 5,000 cells of 33³³
is 3.87 × 10⁻⁴⁷ of it, and the verdict string says *"a vanishing fraction;
treat results as local, not global."* For scale: at 10⁹ cells/sec, enumerating
33³³ takes 2.97 × 10²³ times the age of the universe, and one byte per cell is
about the atom count of the Earth.

So **locality** is the operational primitive. `hamming_ball_size(r)` is exact
across mixed radices (by polynomial convolution, not a single binomial), and
`neighbours()` is a bounded iterator:

| Radius in 33³³ | Cells | Practical? |
| --- | --- | --- |
| 1 | 1,057 | trivially |
| 3 | 1.79 × 10⁸ | yes, scannable |
| 5 | 8.01 × 10¹² | the edge of feasible |

### 3. Reference layers — atlas, almanac, dictionary, catalog

- **Lexicon** (25 terms): controlled vocabulary with synonym resolution.
  "Cpf1" → AsCas12a, "SpyCas9" → SpCas9. An unknown term returns *"unknown
  term"* rather than a guess.
- **Almanac** (23 constants): every number taken from the literature, each
  tagged `reported` / `structural` / `derived` / `engine_default` with its
  source. A test asserts the reported and engine-default key sets are disjoint,
  so the engine's own choices can never be cited as findings.
- **Catalog** (5 works): subject-term cross-reference and a `taken` field
  naming what each paper actually contributed. `provenance_of("ring
  initialization")` returns the Orvieto preprint — which is marked
  `peer_reviewed=False`, because it is one.
- **Circumference**: the declared search boundary, 13 kinds. Every kind states
  where its membership came from, and `undeclared_kinds()` is asserted empty.
  `gene_symbol` is honestly marked *"engine curation, not from the source
  papers"*. Five kinds are excluded by policy — wet-lab protocol, clinical
  dosing, delivery vehicle, patient data, non-human genome — and refusals carry
  reasons.

## The ingestion engine

Four properties, each tested rather than asserted:

| Property | How it is achieved | Test |
| --- | --- | --- |
| append-only | JSON Lines, append mode, `fsync` per line | a later ledger starts with the earlier one byte-for-byte |
| idempotent | SHA-256 over canonical JSON of the payload | re-running a finished batch ingests 0, dedups 2 |
| resumable | state replayed from the ledger, no side file | a fresh engine re-enqueues 0 of 12 |
| bounded | item budget **and** wall-clock budget | stops with `stopped_because = "item budget"` / `"time budget"` |

A truncated final line — the shape a crash actually leaves — is skipped while
every earlier line survives; that is tested by appending half a record. An
adapter that raises costs one request, not the run. Rate limits are per source,
with injected clock and sleep so they are testable without waiting.

Adapters are injected, never hard-wired: `LocalFastaAdapter` works offline,
`EnsemblCdsAdapter` goes through the gene-lookup skill's own calls rather than a
request written here, and a session without the skill degrades to the local
adapter instead of breaking.

**"Ongoing" needs a scheduler.** This module will not schedule itself, and a
session like the one that built it sleeps shortly after going idle. Wire `run()`
to a scheduled task and the ledger handles the rest.

## Real data, and its honest limits

Twelve aging-hallmark genes were retrieved live from Ensembl on GRCh38 via the
gene-lookup skill — canonical transcript CDS, 38,775 bp, every one resolved:

TERT, CDKN2A, TP53, SIRT1, FOXO3, LMNA, ATM, MTOR, KL, IGF1R, NFE2L2, PRKAA1

Each FASTA header carries gene ID, transcript ID, assembly, locus and strand,
and `hallmark_gene_index.csv` repeats it as a table. This closes the seam noted
in the other chat — that `genome.py` was a silo with no real sequence under the
guide design.

Two honest caveats. First, bulk GC of guides drawn from this real substrate is
0.505 against 0.501 for random 20-mers, so real substrate buys you **targetable
loci, not different sequence statistics** — the value is that a guide maps to a
real position in a real transcript, not that the composition differs. Second,
12 CDS is not a genome: a genuine off-target screen needs the whole assembly,
and these sequences are substrate for *design*, not a specificity search.

## Measured kernel behaviour

Group-disjoint 70/30 split, 3,636 records, 5-member ensemble, `state_dim=256`,
`alpha=10`, on 1,119 held-out rows:

| Metric | Value |
| --- | --- |
| Spearman | 0.817 |
| Pearson | 0.837 |
| P@20 | 0.30 |
| NDCG@20 | 0.892 |

Controls that matter more: shuffled labels collapse to −0.046; single kernels
ranged 0.635–0.704 across five LRU seeds, which is why the default ensembles
five members, as Cheng et al. ensemble five models per base language model.

## The finding worth your attention

Per-tier reporting caught a fault that an overall metric hides completely. With
the simulated tier spanning a single variant, the variant-residue channels never
vary, the kernel cannot learn variant effects, and it ranked the 36 curated rows
at Spearman **−0.77** — almost exactly backwards — while scoring 0.71 on
simulated rows.

`simulate_variant_panel()` fixes it by spanning every named variant and scaling
by curated PAM preference. The cost is surfaced rather than buried:
`has_curated_conditioning` becomes True and `evaluate()` attaches
`curated_metrics_warning`, because the curated tier is then no longer an
independent test set. The weaker but honest single-variant configuration remains
the default.

## Wiring it in

```python
# enigma_engine/__init__.py
from .biokernel import BioKernel, BioKernelEnsemble, HybridDataset, build_hybrid
from .biodata import DatasetRegistry, DetectionRecord, OffTargetRecord, build_registry
from .bioatlas import (ATLAS_ALMANAC, ATLAS_CATALOG, ATLAS_LEXICON,
                       PAPER_CIRCUMFERENCE, extended_library_space, library_space)
from .bioingest import IngestionEngine, LocalFastaAdapter, IngestRequest
```

```python
# address a cell of 33^33 and score it
from enigma_engine.bioatlas import extended_library_space
sp = extended_library_space(33)
print(f"{sp.size:.3E} cells")                 # 1.291E+50
cell = sp.address(sp.size // 3)               # O(33), exact
assert sp.index_of(cell) == sp.size // 3

# ingest real sequence in bounded, resumable runs
from enigma_engine.bioingest import IngestionEngine, LocalFastaAdapter, IngestRequest
eng = IngestionEngine("ledger.jsonl")
eng.register(LocalFastaAdapter(path="enigma_engine/assets/hallmark_cds_grch38.fasta"))
eng.enqueue([IngestRequest("local_fasta", "gene_symbol", g) for g in ("TERT", "TP53")])
while eng.pending():
    print(eng.run(max_items=5, max_seconds=30).as_dict()["ingested"])

# off-target screening on that real substrate
from enigma_engine.biodata import simulate_off_targets
rows = simulate_off_targets(n_guides=60, reference="".join(eng.sequences().values()))
```

Two seams are open on your side, and I did not guess at them:

1. **`crispr.py` scorer name.** `_engine_guide_score` probes `crispr.score_guide`
   then `crispr.guide_score`. Add your scorer's name to that tuple and the
   simulated tier uses your scoring instead of the fallback.
2. **Lateral bridges and HUD.** `rank_candidates`, `member_spread`,
   `Lexicon.define` and `Circumference.check` are the natural hooks for bridges
   and for a CRISPR Lab panel. I left `lateral.py` and the HUD untouched, since
   neither is in this container.

## Running the tests

```
python -m pytest tests/ -q        # count in HANDOFF.json (tests.summary)
```
