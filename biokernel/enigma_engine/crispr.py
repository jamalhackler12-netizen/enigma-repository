"""Transparent, deterministic on-target guide-activity model.

This is the module `biokernel._engine_guide_score` probes: it exposes
`score_guide(proto, pam=None, nuclease=None)` and returns a float normalised to
[0.0, 1.0].

What this score is
------------------
An **on-target activity predictor**: a documented sequence/thermodynamic
heuristic over the spacer. Every term below is written out in full so a reader
can see exactly where a number comes from. It is deterministic (no RNG, no
fitted weights from an unpublished table) and it is *simulated* tier: it is a
model output, never a measurement, and must be reported as `tier="simulated"`
with `basis="enigma_engine.crispr.score_guide"`.

What this score is **not**
--------------------------
It is **not** an off-target risk score and **not** CFD. Per `AGENTS.md` §5 there
is no curated off-target tier in this package, and nothing here may be reported
as off-target risk, specificity, or a mismatch tolerance. The seed term here
measures seed-region duplex stability for *on-target* cutting only.

Model terms
-----------
1. **Spacer GC content** - Gaussian optimum near 0.5 (broad, sigma 0.18): very
   AT-rich spacers load poorly, very GC-rich spacers are hard to unwind.
2. **Seed-region stability** - mean nearest-neighbour stacking (a reduced,
   sign-only RNA/DNA-like stacking scale) over the PAM-proximal seed, mapped
   through a logistic with a mid-range optimum.
3. **Homopolymer penalty** - runs >= 4 are penalised; a run of >= 5 (notably
   TTTT, a Pol III terminator) is penalised harder.
4. **PAM-proximal nucleotide weights** - small, explicit per-position
   preferences over the last four spacer positions, plus a PAM term when a PAM
   is supplied.

All weights are stated as module constants. Change them and the behaviour
changes visibly; nothing is hidden in a pickle.
"""

from __future__ import annotations

import math
from typing import Dict, Optional, Sequence

__all__ = [
    "score_guide",
    "score_components",
    "SCORE_TIER",
    "SCORE_BASIS",
    "GC_OPTIMUM",
    "GC_SIGMA",
    "SEED_LEN",
    "STACKING",
    "PAM_PROXIMAL_WEIGHTS",
]

#: Provenance of anything this module returns.
SCORE_TIER = "simulated"
SCORE_BASIS = "enigma_engine.crispr.score_guide:on_target_activity_model_v1"

#: This scorer predicts on-target activity only. See module docstring.
NOT_AN_OFF_TARGET_SCORE = True

GC_OPTIMUM = 0.5
GC_SIGMA = 0.18

#: PAM-proximal seed length (3' end of the spacer for a 3'-PAM nuclease).
SEED_LEN = 8

#: Reduced nearest-neighbour stacking scale (arbitrary, monotone in GC-content
#: of the dinucleotide). Used only through its mean over the seed, so only the
#: ordering matters.
STACKING: Dict[str, float] = {
    "AA": 0.20, "AT": 0.25, "AC": 0.45, "AG": 0.45,
    "TA": 0.15, "TT": 0.20, "TC": 0.40, "TG": 0.45,
    "CA": 0.45, "CT": 0.45, "CC": 0.70, "CG": 0.80,
    "GA": 0.45, "GT": 0.45, "GC": 0.85, "GG": 0.70,
}
SEED_STACK_OPTIMUM = 0.50
SEED_STACK_SLOPE = 6.0

#: Per-position base preferences for the four PAM-proximal spacer positions,
#: ordered from the PAM-distal end of that window to the position abutting the
#: PAM. Multiplicative, centred on 1.0.
PAM_PROXIMAL_WEIGHTS: Sequence[Dict[str, float]] = (
    {"A": 1.00, "C": 1.02, "G": 1.03, "T": 0.97},
    {"A": 0.99, "C": 1.03, "G": 1.04, "T": 0.95},
    {"A": 0.98, "C": 1.04, "G": 1.06, "T": 0.93},
    {"A": 0.96, "C": 1.05, "G": 1.08, "T": 0.90},
)

HOMOPOLYMER_4_PENALTY = 0.80
HOMOPOLYMER_5_PENALTY = 0.60
POLY_T_TERMINATOR_PENALTY = 0.70

_VALID = frozenset("ACGT")


def _clean(seq: Optional[str]) -> str:
    if not seq:
        return ""
    s = str(seq).strip().upper().replace("U", "T")
    return "".join(c for c in s if c in _VALID or c == "N")


def _gc_fraction(seq: str) -> float:
    bases = [c for c in seq if c in _VALID]
    if not bases:
        return 0.0
    return sum(1 for c in bases if c in "GC") / len(bases)


def _gc_term(spacer: str) -> float:
    gc = _gc_fraction(spacer)
    return math.exp(-((gc - GC_OPTIMUM) ** 2) / (2.0 * GC_SIGMA ** 2))


def _seed_stability_term(spacer: str) -> float:
    seed = spacer[-SEED_LEN:] if len(spacer) >= SEED_LEN else spacer
    pairs = [seed[i:i + 2] for i in range(len(seed) - 1)]
    vals = [STACKING[p] for p in pairs if p in STACKING]
    if not vals:
        return 0.5
    mean_stack = sum(vals) / len(vals)
    # Logistic with a mid-range optimum: too weak a seed duplex fails to engage,
    # too strong a one resists unwinding. Symmetric penalty around the optimum.
    dev = abs(mean_stack - SEED_STACK_OPTIMUM)
    return 1.0 / (1.0 + math.exp(SEED_STACK_SLOPE * (dev - 0.25)))


def _homopolymer_term(spacer: str) -> float:
    if not spacer:
        return 1.0
    longest, run, longest_base = 1, 1, spacer[0]
    for a, b in zip(spacer, spacer[1:]):
        run = run + 1 if a == b else 1
        if run > longest:
            longest, longest_base = run, b
    term = 1.0
    if longest >= 5:
        term *= HOMOPOLYMER_5_PENALTY
    elif longest >= 4:
        term *= HOMOPOLYMER_4_PENALTY
    if longest_base == "T" and longest >= 4:
        term *= POLY_T_TERMINATOR_PENALTY
    return term


def _pam_proximal_term(spacer: str) -> float:
    window = spacer[-len(PAM_PROXIMAL_WEIGHTS):]
    offset = len(PAM_PROXIMAL_WEIGHTS) - len(window)
    term = 1.0
    for i, base in enumerate(window):
        term *= PAM_PROXIMAL_WEIGHTS[offset + i].get(base, 1.0)
    return term


def _pam_term(pam: Optional[str]) -> float:
    """Small bonus for a canonical purine-rich PAM; neutral when no PAM given.

    Deliberately weak: PAM compatibility is the nuclease table's business
    (`biokernel.matches_motif`), not this scorer's.
    """
    p = _clean(pam)
    if not p:
        return 1.0
    core = [c for c in p[1:] if c in _VALID]
    if not core:
        return 1.0
    purine = sum(1 for c in core if c in "AG") / len(core)
    return 0.92 + 0.12 * purine


def score_components(
    proto: str,
    pam: Optional[str] = None,
    nuclease: Optional[str] = None,
) -> Dict[str, float]:
    """Return every multiplicative term, for inspection and for tests."""
    spacer = _clean(proto)
    return {
        "gc": _gc_term(spacer),
        "seed_stability": _seed_stability_term(spacer),
        "homopolymer": _homopolymer_term(spacer),
        "pam_proximal": _pam_proximal_term(spacer),
        "pam": _pam_term(pam),
        "gc_fraction": _gc_fraction(spacer),
    }


def score_guide(
    proto: str,
    pam: Optional[str] = None,
    nuclease: Optional[str] = None,
) -> float:
    """Predicted **on-target** guide activity in [0.0, 1.0].

    Signature matches what `biokernel._engine_guide_score` calls:
    `fn(protospacer, pam=pam, nuclease=nuclease)`. `nuclease` is accepted for
    that compatibility and does not change the sequence terms; PAM compatibility
    per nuclease is enforced by the nuclease table, not here.

    The return value is tier `simulated` (`SCORE_TIER`) with basis
    `SCORE_BASIS`. It is not an off-target or CFD risk score.
    """
    spacer = _clean(proto)
    if not spacer:
        return 0.0
    c = score_components(spacer, pam=pam, nuclease=nuclease)
    raw = c["gc"] * c["seed_stability"] * c["homopolymer"] * c["pam_proximal"] * c["pam"]
    # Normalising divisor: the product's practical ceiling (gc<=1, seed<=~0.82,
    # homopolymer<=1, pam_proximal<=~1.23, pam<=1.04). Stated, not fitted.
    score = raw / 0.90
    return float(min(1.0, max(0.0, score)))


# Aliases probed by ENGINE_SCORER_NAMES, kept pointing at one implementation.
guide_score = score_guide
on_target_score = score_guide
