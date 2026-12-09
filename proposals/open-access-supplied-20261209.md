# Open-access supplied-tier harvest — 2026-12-09

Branch `harvester/open-access-supplied-20261209`. Nothing in this proposal has
been ingested. No ledger file was read for writing, created or modified, and
`ingest_runner.py` was not run. The commands below are for a maintainer.

## Gap this addresses

`HANDOFF.json` `registry_counts` shows **zero supplied-tier rows in every
collection**: off_target 0/1000 simulated, base_edit 23 curated + 800 simulated,
prime_edit 0, detection 6 curated. `biosupplied.py` names the missing piece
explicitly — the Cheng et al. NNAN sequence-activity measurements.

## What was retrieved

### 1. Cheng et al. 2026 — staged

DOI 10.1038/s41467-026-79035-1, PMCID PMC13816944, open access. Source Data
file, sheet `Fig. 4A`, **n = 128** measured values (8 variants x 4 PAM families
x 4 replicates), published scale normalised relative activity, range
0.01769255 - 10.2961523. Staged at
`biokernel/supplied/slugcas9_nnan/` with a `PROVENANCE.md`.

Verified against the real loader in session: 128 read, 128 accepted, 0 refused,
tier `supplied`, output range [0.00172, 1.0] under an explicitly stated
`scale='divide', divisor=10.2961523`.

### 2. CRISPRon-BE — documented, tables not committed

DOI 10.1038/s41467-025-65200-5, PMCID PMC12595020, open access; data from
github.com/RTH-tools/crispron-BE at commit c5b28d4. Guide-level editing
efficiency on the `edit_fraction` scale: **ABE n = 22,206**, **CBE n = 21,831**.
~4.7 MB per CSV, so `proposals/supplied_candidates/crispron_be/` carries the
provenance plus a converter that regenerates both files byte-for-byte, with
sha256 checksums for verification.

### 3. PRIDICT2.0 — not retrieved

DOI 10.1038/s41587-024-02268-2, PMID 38907037. Europe PMC reports
`isOpenAccess: N`. No open-access supplementary efficiency table was obtained,
so nothing was staged and `prime_edit` stays empty by design (AGENTS.md rule 5:
a 3-fold PE2/PE1 ratio is not an efficiency).

## Two honest absences

- **The 114,277-variant table named in `biosupplied.py` is not open as a table.**
  The authors publish raw Illumina reads (SRA PRJNA1516139; Zenodo
  10.5281/zenodo.22035458, CC-BY-4.0, ~8 GB) and processing code
  (github.com/SophieSarceau/SequenceDisplay-ML, Apache-2.0) — not the processed
  sequence-activity matrix. Producing it means running the authors' pipeline
  over the FASTQ files. That is a separate job to be decided on, not something
  to approximate. The 128 staged rows are a small, verified sample of the same
  system, not a stand-in for it.
- **PAM granularity.** The staged rows carry a PAM *family* label, not a
  concrete PAM, so `pam_family()` buckets all 128 as `other`. Recorded as a
  schema question for a maintainer; no concrete PAMs were invented.

## Scale discipline

Two scales are involved and they are kept in separate files, separate
directories and separate provenance documents:

| Dataset | Scale | Never pooled with |
| --- | --- | --- |
| Cheng Fig. 4A | `relative_activity` (after an explicit divide) | the base-editing tables |
| CRISPRon-BE ABE/CBE | `edit_fraction` (`editingeff / 100`) | the Cheng table |

Note that `load_supplied_activity` builds a `HybridDataset` of
`SequenceActivityRecord`s, which `HANDOFF.json` labels `relative_activity`.
Routing the CRISPRon-BE `edit_fraction` values through it would place
edit-fraction numbers in a relative-activity container. That is a decision for a
maintainer, and is the reason those tables are a candidate rather than a staged
supplied asset.

## Maintainer commands

`ingest_runner.py` remains the sole entry point; nothing below was executed.

```bash
cd biokernel
python3 ingest_runner.py status
python -m pytest tests/ -q

# regenerate the CRISPRon-BE candidate tables from the authors' repository
python3 ../proposals/supplied_candidates/crispron_be/build_crispron_be_supplied.py \
    --crispron-be /path/to/clone/of/RTH-tools/crispron-BE \
    --out /path/to/output/dir
```

Counts in this document come from `HANDOFF.json` and from files read in session;
none is hardcoded from memory. Every number above is tier-labelled: `supplied`
for the measured tables, `curated`/`simulated` only where quoted from
`HANDOFF.json`.
