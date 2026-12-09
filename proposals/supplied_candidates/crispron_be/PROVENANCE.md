# CRISPRon-BE guide-level editing efficiency — supplied-tier candidate (NOT staged as data)

## Source

| Field | Value |
| --- | --- |
| Paper | Sun Y, Qu K, Corsi GI, Anthon C, Pan X, Xiang X, Jensen LJ, Lin L, Luo Y, Gorodkin J. *Deep learning models simultaneously trained on multiple datasets improve base-editing activity prediction.* Nat Commun (2025). |
| DOI | 10.1038/s41467-025-65200-5 |
| PMID / PMCID | 41203686 / PMC12595020 (open access, verified via Europe PMC REST in session) |
| Data | github.com/RTH-tools/crispron-BE, `data_for_model_development_V1.0/` (`ABE_train.tsv.gz`, `ABE_test.tsv.gz`, `CBE_train.tsv.gz`, `CBE_test.tsv.gz`), dataset version 1.0 dated 27 August 2025 |
| Repo commit retrieved | c5b28d4362b84c7e933e3715346ffbc1181fd6f2 |
| Retrieved on | 2026-12-09 |

## Tier and scale

**supplied** (weight 4.0). Author-published measurements, transcribed, never
generated. Scale is **`edit_fraction`** (fraction, 0-1, higher_is_better) — the
`base_edit` schema's scale. It is *not* `relative_activity` and the two are never
pooled; `DatasetRegistry.assert_comparable()` raises instead.

## Exact counts, verified in session

| Table | Guide-level rows (`n`) | edit_fraction range | sha256 |
| --- | --- | --- | --- |
| ABE (train + test) | **22,206** | 0.0 - 1.0 | `7364cd9c5f51ebd624fb09aee233289407ef192e4190e08b2e54198b13ff00a4` |
| CBE (train + test) | **21,831** | 0.0 - 1.0 | `36f1c7bc732591e0922a94b5df5a0139e6e49d74ef5b2991f19f04dc5db580d3` |

The authors' files are per-**outcome** (one row per edited outcome sequence):
119,315 + 37,509 ABE and 156,517 + 42,093 CBE data lines. `editingeff` is a
per-**guide** property repeated across that guide's outcome rows. The converter
deduplicates on (`refs`, `surro_target`, `source`) and asserts that every
duplicate carries an identical `editingeff`, so the row count above is a
deduplication of author values, never an aggregation or a derivation.
`edit_fraction` is `editingeff / 100` — a unit change the authors' own README
documents (`editingeff` is a percentage), recorded here rather than applied
silently.

## Why the tables themselves are not committed

Each formatted CSV is ~4.7 MB (9.3 MB together), against a repository that is
currently well under 1 MB of text. Rather than add a bulk binary-sized payload
to a handoff surface, `build_crispron_be_supplied.py` reproduces both CSVs
byte-for-byte from the authors' published files, and the sha256 values above let
a reviewer verify the result. A maintainer who wants the CSVs in-tree can say so
and they will be added.

## Caveats

1. **Mixed provenance inside one table.** The `dataset_source` column keeps the
   authors' own labels: `surro-seq`, `song`, `arbab`, `kissling_max`,
   `kissling_8e` (and `surro-seq_test`). These are different assays and
   different editors aggregated by the CRISPRon-BE authors for training. Treat
   `dataset_source` as a required grouping variable, not metadata to drop.
2. **ABE and CBE are different editors** and are kept in separate files.
3. **Efficiencies are read fractions from a screen**, not per-locus efficiencies
   in any particular cell context, and `total_reads` varies by orders of
   magnitude: low-coverage guides carry much wider uncertainty than the bare
   fraction suggests. `total_reads` and `edited_reads` are carried so that
   weighting is possible.
4. Values of exactly 0.0 and 1.0 occur and are the authors' values.
5. **This does not fill the prime-editing hole.** PRIDICT2.0
   (10.1038/s41587-024-02268-2, PMID 38907037) was checked: Europe PMC reports
   `isOpenAccess: N`. No open-access supplementary efficiency table was
   retrieved for it, so nothing from it is staged. `prime_edit` stays empty by
   design, per AGENTS.md rule 5.
6. No protocol, reagent, concentration or dose is reproduced; only sequences,
   read counts and measured outcome fractions.
