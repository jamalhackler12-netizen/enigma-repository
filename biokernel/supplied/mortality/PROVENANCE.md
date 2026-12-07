# US cohort mortality — provenance and caveats

Human Mortality Database, United States, death rates (cohort 5×5), file last
modified 09 June 2026, Methods Protocol v6 (2017). Background document: *About
mortality data for the United States*, Mila Andreeva, last updated by Magali
Barbieri, 10 June 2026.

Supplied by the operator. This is **measured data**, not simulated, and it is the
first such series in this package besides the Ensembl sequence. It is not a
BioKernel tier: it carries no sequence and no activity, so it sits here as a
supplied asset for the Engine's Gompertz–Makeham and lifespan models rather than
in any `DatasetRegistry` collection.

## The caveat that changes the answer

**The series starts in 1933**, because death registration reached national
coverage that year with the admission of Texas to the Death Registration Area.
Every cohort is therefore observed only over the window where it overlaps
1933–2024, and the window slides:

| Cohort | Ages observed |
| --- | --- |
| 1852–54 | 80–110 only |
| 1910–14 | 20–110 |
| 1990–94 | 0–25 only |

Fitting each cohort over its own window and comparing across cohorts measures
which part of the mortality curve happened to be visible, not how mortality
changed. Done naively the Gompertz slope appears to collapse (r = −0.66 against
birth year, a 14-fold spread, negative for recent cohorts). Restricted to ages
40–80, a band many cohorts share, **the trend reverses to r = +0.83** and the
spread narrows to 1.18×. The sign flip is the whole point: use
`in_common_band_40_80`, or state the band you used.

This was inferred from the data before the background document was read, and the
document confirms it independently.

## Breaks in the series that a cross-cohort fit must respect

- **Territory.** Alaska and Hawaii are excluded before 1959 and included from
  1959 (50 states and DC).
- **Residence basis.** Deaths cover residents *and* non-residents (de facto) for
  1933–1969, and residents only (de jure) from 1970. That is a definitional
  break at 1970, not a change in mortality.
- **Denominators are revised.** The Census Bureau revises the entire estimate
  series back to the last census with each annual release, and the February 2026
  revision substituted final intercensal estimates for 2010–2019. Rates are
  therefore not stable across HMD vintages; pin the vintage when quoting a
  number.
- **Pre-1989 Lexis allocation is modelled.** Where the date of birth is absent,
  deaths are split between Lexis triangles assuming a uniform distribution
  within month or day cells. Fine in aggregate, weaker for any single cell.
- **Ages 100+ are aggregated.** Non-zero counts below 10 are suppressed for
  confidentiality, which has so far occurred only at ages 100 and above, so
  those ages are reconstructed from grouped counts.

## One caveat that bears directly on the sex finding

The fits here give a **steeper Gompertz slope for women than men** (0.0731 vs
0.0702 per year in the common band) despite women's lower absolute rates. The
2020 census overcounted the population aged 50 and over, and by sex unevenly —
0.55% for males against **2.63% for females**. An inflated female denominator
deflates female death rates at exactly the ages this fit uses.

HMD does not use raw census counts; it uses Census Bureau estimates already
adjusted for that coverage error, so the finding is not obviously contaminated.
But the direction of the bias is the direction that would have to be ruled out,
and nothing here rules it out. Treat the sex gap as suggestive, not established.

## What was computed

`hmd_cohort_gompertz.png` — three panels: the naive fit, the common-band fit,
and the Makeham term over cohorts.

`gm_fits.csv` — Gompertz–Makeham μ = A + B·exp(b·age) by least squares over ages
20–85, one row per cohort with the number of age groups actually present.

Over well-observed cohorts (12 or more of the 14 age groups in the window):

- Makeham term **A falls about eight-fold**, 0.0068 → 0.00083 per year,
  r = −0.82 against birth year.
- Gompertz **b rises**, 0.074 → 0.108, r = +0.64; doubling time 9.4 → 6.4 years.
- Mortality doubling time in the common band: **9.65 years**.

Falling age-independent mortality alongside a steepening age gradient is the
compensation pattern — deaths compressed into later life rather than postponed
uniformly. The *b* trend is the weaker of the two: it is still partly exposed to
the same truncation at the recent end, which is why panel c separates
well-observed from truncated cohorts.

## Files

| File | What it is |
| --- | --- |
| `hmd_us_cohort_death_rates.csv` | The parsed series, 695 rows, with `observed`, `window_age_lo`, `window_age_hi`, `in_common_band_40_80` so the truncation travels with the data |
| `gm_fits.csv` | Per-cohort A, B, b and the fit count |
| `hmd_cohort_gompertz.png` | The three-panel figure |

Simulation-only rules still apply to anything built on this: it is a mortality
series, and it carries no protocol, reagent or dose.
