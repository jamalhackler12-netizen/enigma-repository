# SlugCas9 NNAN variant relative activity — Cheng et al. 2026 (supplied-tier candidate)

## Source

| Field | Value |
| --- | --- |
| Paper | Cheng L, Zheng X, Ding H, Jiang SJ, Hu Y, Wang C, Li CL, Tian Z, Leeuwon RJ, Rui J, Ye H, Yuan T, Liu Y, Yang K, Zhou B, Huang X, Xiao H. *Sequence Display generates large-scale sequence-activity datasets for reprogramming SlugCas9 toward difficult-to-access PAMs.* Nat Commun 17:12106 (2026). |
| DOI | 10.1038/s41467-026-79035-1 |
| PMID / PMCID | 43108133 / PMC13816944 (open access, verified via Europe PMC REST in session) |
| File retrieved | Source Data file `41467_2026_79035_MOESM6_ESM.xlsx`, sheet `Fig. 4A` |
| Retrieved from | static-content.springer.com ESM path for the article DOI |
| Retrieved on | 2026-12-09 |
| Related accessions (NOT ingested) | SRA BioProject PRJNA1516139; Zenodo 10.5281/zenodo.22035458 (raw Illumina FASTQ, ~8 GB, CC-BY-4.0) |

## Tier

**supplied** (weight 4.0). These are author-published measurements transcribed
verbatim from the Source Data file. They are not engine output and not the
curated qualitative levels; no value here was simulated, interpolated or
rounded.

## Contents

| Property | Value |
| --- | --- |
| Rows (`n`) | **128** |
| Structure | 8 SlugCas9 five-residue variants x 4 PAM families (NNAA, NNAT, NNAC, NNAG) x 4 replicate values |
| Variants | NWMKW, NGQRR, SDRTR, GRRCR, SQRTR, ADRTR, ADRRK, NSMEK (wild type) |
| Value column | `normalized_relative_activity` |
| Scale as published | normalised relative activity, **not** 0-1: observed range 0.01769255 - 10.2961523 |
| Target schema scale | `relative_activity` (unitless 0-1, higher_is_better) |
| sha256 | `148be1ea74141c623ceb7fbdb24dff88dd6fccdcb359f22fb73e5758564ea8f9` |

Library positions 984/985/990/1012/1016 are implied by the five-residue strings;
`load_supplied_activity` expands them to slash notation itself.

## Scale — read this before loading

The published values are **not** on 0-1 and must not be silently rescaled.
`biosupplied.load_supplied_activity` requires `scale` explicitly; there is no
default. The raw published number is kept in the CSV so any rescaling stays
reversible, and the loader records `raw_activity` per record.

Verified load in this session (`scale='divide'`, `divisor=10.2961523`, the
dataset maximum, stated rather than inferred):

- rows_read 128, accepted 128, refused 0
- activity_range_in [0.01769255, 10.2961523]
- activity_range_out [0.0017183652188206271, 1.0]
- tier `supplied`

Dividing by the dataset maximum is a **choice**, not a property of the data. It
makes the most active variant/PAM cell exactly 1.0. Any downstream comparison
with another collection on `relative_activity` inherits that choice.

## Caveats

1. **`pam` holds a PAM family label, not a concrete PAM.** The Source Data gives
   activity per NNAN family, not per concrete 4-mer. `pam_family()` buckets
   literal `NNAA`-style strings as `other` (it expects ACGT), so the verified
   load reported `pam_families_seen: {other: 128}`. This is a schema mismatch to
   resolve with a maintainer, not something to paper over by inventing concrete
   PAMs.
2. **Replicates are rows, not an aggregate.** Four values per variant/PAM cell
   are kept separate. No mean was computed, so none can be mistaken for a
   measurement.
3. **This is not the 114,277-variant dataset** named in `biosupplied.py`. That
   dataset's processed sequence-activity table is **not** published as an open
   table: the authors deposit raw FASTQ (PRJNA1516139 / Zenodo 22035458) plus
   processing code (github.com/SophieSarceau/SequenceDisplay-ML, Apache-2.0).
   Generating it would mean running the authors' pipeline over ~8 GB of reads,
   which is a separate, declared piece of work. The gap stays open.
4. **Fig. 4E/4H and Supplementary Fig. 8 base-editing panels were not taken**
   into this file: they are `edit_fraction`-scale percentages and pooling them
   with `relative_activity` is exactly what `assert_comparable()` exists to stop.
5. No wet-lab protocol, reagent, concentration or dose from the source paper is
   reproduced here; only measured outcome values and sequence identifiers.

## Loading (operator runs this; nothing here was ingested)

```python
from enigma_engine.biosupplied import ColumnMap, load_supplied_activity

ds, report = load_supplied_activity(
    'supplied/slugcas9_nnan/cheng2026_slugcas9_nnan_fig4a_relative_activity.csv',
    ColumnMap(activity='normalized_relative_activity', pam='pam',
              variant='variant_residues', nuclease='nuclease',
              record_id='record_id'),
    scale='divide', divisor=10.2961523,
    source='cheng2026:s41467-026-79035-1:SourceData:Fig.4A')
```
