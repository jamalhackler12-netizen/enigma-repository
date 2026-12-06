"""Additional record schemas for the Enigma Engine hybrid bio kernel.

`biokernel.py` carries one schema: nuclease sequence-activity on a 0-1 relative
scale. Three kinds of data in the source papers do not fit that schema, and were
left out of v1.0.0 rather than forced into it. This module gives each its own
validated record type, its own declared scale, and its own honest account of
what is and is not curated:

    OffTargetRecord   guide/target pairs with mismatch structure.  Simulated and
                      supplied only -- no curated tier, because GUIDE-seq or
                      CIRCLE-seq calls are not in hand (see NO_CURATED_NOTES).
    BaseEditRecord    per-position editing inside the activity window of
                      protospacer positions 4-8 (Zheng 2024).  Curated tier
                      holds window geometry and editor classes, not efficiencies.
    PrimeEditRecord   spacer, primer binding site and RT template as three
                      separate validated fields -- the "second schema" that a
                      pegRNA needs and that a single sequence column cannot hold.
    DetectionRecord   assay sensitivity on a log10-molar scale.  This one has a
                      real curated tier: six limits of detection transcribed
                      from Yin et al. 2026.

The scales are kept apart deliberately. A 0-1 relative activity and a log10
molar limit of detection are not comparable, and `DatasetRegistry` refuses to
merge two schemas whose scales differ rather than letting a mean be taken across
them.

Simulation for teaching and research planning, as everywhere in this engine.
Reagent concentrations are deliberately NOT carried by DetectionRecord even
though the source paper states them: a limit of detection is a performance
figure, a reagent concentration is a protocol, and protocols stay out
(AGENTS.md rule 11).
"""

from __future__ import annotations

import csv
import math
import os
from dataclasses import dataclass, field, asdict
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

from .biokernel import (
    ALPHABET,
    BASE_EDIT_WINDOW,
    SIMULATION_NOTICE,
    Tier,
    _clean,
    _stable_hash,
    gc_fraction,
    load_nuclease_table,
    matches_motif,
    pam_family,
)

__all__ = [
    "Scale",
    "SCALES",
    "NO_CURATED_NOTES",
    "OffTargetRecord",
    "BaseEditRecord",
    "PrimeEditRecord",
    "DetectionRecord",
    "DatasetRegistry",
    "EDITOR_CLASSES",
    "PRIME_EDITOR_SYSTEMS",
    "curated_detection_records",
    "curated_base_edit_records",
    "curated_prime_edit_records",
    "curated_off_target_records",
    "seed_weighted_off_target_score",
    "simulate_off_targets",
    "simulate_base_edits",
    "hamming_profile",
]


# --------------------------------------------------------------------------- #
# Scales
# --------------------------------------------------------------------------- #

@dataclass(frozen=True)
class Scale:
    """A declared measurement scale, so two schemas never get averaged together."""

    key: str
    label: str
    units: str
    lo: float
    hi: float
    direction: str          # "higher_is_better" or "lower_is_better"

    def validate(self, value: float) -> float:
        v = float(value)
        if not self.lo <= v <= self.hi:
            raise ValueError(
                f"{self.label} {v} outside {self.key} range [{self.lo}, {self.hi}]"
            )
        return v


SCALES: Dict[str, Scale] = {
    "relative_activity": Scale(
        "relative_activity", "relative activity", "unitless", 0.0, 1.0, "higher_is_better",
    ),
    "edit_fraction": Scale(
        "edit_fraction", "edited read fraction", "fraction", 0.0, 1.0, "higher_is_better",
    ),
    "log10_molar_lod": Scale(
        # 1 M down to 1e-20 M; the SCas9 paper's best figure is 0.1 aM = 1e-19 M
        "log10_molar_lod", "limit of detection", "log10 M", -20.0, 0.0, "lower_is_better",
    ),
}


#: Why a given schema has no curated tier. Stated in data, not buried in prose,
#: so a caller can print the reason rather than wonder.
NO_CURATED_NOTES: Dict[str, str] = {
    "off_target": (
        "No curated off-target tier. Genuine off-target calls come from GUIDE-seq, "
        "CIRCLE-seq or similar assays, and none of the source papers supplies a "
        "call set here. The curated nuclease table contributes seed lengths only. "
        "Load real calls as a supplied tier; do not treat simulated mismatch "
        "scores as off-target predictions."
    ),
    "prime_edit": (
        "No curated prime-editing efficiencies. Zheng et al. 2024 describe PE2 as "
        "a nickase fused to an engineered reverse transcriptase, reporting roughly "
        "a 3-fold gain over PE1, and PE3 as PE2 plus a second nicking sgRNA. Those "
        "are architecture facts, carried in PRIME_EDITOR_SYSTEMS. A 3-fold ratio "
        "is not an efficiency, so no activity value is invented from it."
    ),
}


# --------------------------------------------------------------------------- #
# Shared validation helpers
# --------------------------------------------------------------------------- #

def _require_acgt(seq: str, name: str, allow_empty: bool = False) -> str:
    seq = _clean(seq)
    if not seq and not allow_empty:
        raise ValueError(f"{name} must not be empty")
    bad = set(seq) - set(ALPHABET)
    if bad:
        raise ValueError(f"{name} has non-ACGT characters: {sorted(bad)}")
    return seq


def _require_tier(tier: str) -> str:
    if tier not in Tier.ALL:
        raise ValueError(f"unknown tier {tier!r}; expected one of {Tier.ALL}")
    return tier


def hamming_profile(guide: str, target: str) -> Tuple[int, ...]:
    """1-based positions at which guide and target differ."""
    guide, target = _clean(guide), _clean(target)
    if len(guide) != len(target):
        raise ValueError(
            f"guide and target must be the same length; got {len(guide)} and {len(target)}"
        )
    return tuple(i + 1 for i, (a, b) in enumerate(zip(guide, target)) if a != b)


# --------------------------------------------------------------------------- #
# Off-target
# --------------------------------------------------------------------------- #

@dataclass
class OffTargetRecord:
    """A guide paired with a near-match genomic target.

    `cleavage` is on the relative_activity scale. Mismatch structure is derived,
    not supplied, so it cannot disagree with the sequences.
    """

    record_id: str
    nuclease: str
    guide: str
    target: str
    pam: str
    cleavage: float
    tier: str
    source: str = ""
    seed_len: int = 10
    pam_side: str = "3prime"
    locus: str = ""
    weight: float = 1.0
    group: str = ""
    meta: Dict[str, str] = field(default_factory=dict)

    scale = SCALES["relative_activity"]

    def __post_init__(self) -> None:
        self.guide = _require_acgt(self.guide, "guide")
        self.target = _require_acgt(self.target, "target")
        self.pam = _require_acgt(self.pam, "pam", allow_empty=True)
        _require_tier(self.tier)
        self.cleavage = self.scale.validate(self.cleavage)
        if self.pam_side not in ("3prime", "5prime"):
            raise ValueError(f"pam_side must be 3prime or 5prime, got {self.pam_side!r}")
        if int(self.seed_len) < 1:
            raise ValueError("seed_len must be at least 1")
        self.seed_len = int(self.seed_len)
        self.mismatch_positions = hamming_profile(self.guide, self.target)
        if not self.group:
            self.group = self.guide

    # -- derived -------------------------------------------------------------#

    @property
    def n_mismatches(self) -> int:
        return len(self.mismatch_positions)

    @property
    def seed_positions(self) -> Tuple[int, ...]:
        """Seed window, 1-based, on whichever side the PAM sits."""
        n = len(self.guide)
        if self.pam_side == "3prime":
            return tuple(range(n - self.seed_len + 1, n + 1))
        return tuple(range(1, self.seed_len + 1))

    @property
    def seed_mismatches(self) -> int:
        seed = set(self.seed_positions)
        return sum(1 for p in self.mismatch_positions if p in seed)

    @property
    def is_on_target(self) -> bool:
        return self.n_mismatches == 0

    def as_dict(self) -> Dict[str, object]:
        d = asdict(self)
        d.update({
            "n_mismatches": self.n_mismatches,
            "seed_mismatches": self.seed_mismatches,
            "mismatch_positions": ";".join(str(p) for p in self.mismatch_positions),
            "scale": self.scale.key,
        })
        return d


def seed_weighted_off_target_score(
    guide: str,
    target: str,
    seed_len: int = 10,
    pam_side: str = "3prime",
    pam: str = "",
    pam_motif: str = "",
    seed_penalty: float = 0.22,
    distal_penalty: float = 0.72,
) -> float:
    """The engine's own seed-weighted mismatch penalty.

    This is NOT the CFD score. Cutting-frequency determination, referenced by Kim
    et al. 2025, requires the published per-position per-substitution mismatch
    matrix from Doench et al., which is not bundled here. What this computes is a
    transparent two-zone geometric penalty: each PAM-proximal (seed) mismatch
    multiplies the score by `seed_penalty`, each distal mismatch by
    `distal_penalty`, and a PAM that fails the nuclease motif multiplies by 0.1.

    It is a stand-in that makes seed-region structure learnable, not a validated
    specificity predictor. Do not report its output as an off-target risk.
    """
    guide, target = _clean(guide), _clean(target)
    positions = hamming_profile(guide, target)
    n = len(guide)
    if pam_side == "3prime":
        seed = set(range(n - int(seed_len) + 1, n + 1))
    else:
        seed = set(range(1, int(seed_len) + 1))

    score = 1.0
    for p in positions:
        score *= seed_penalty if p in seed else distal_penalty
    if pam and pam_motif and not matches_motif(pam, pam_motif):
        score *= 0.1
    return float(min(1.0, max(0.0, score)))


def curated_off_target_records() -> List[OffTargetRecord]:
    """Empty by design. See NO_CURATED_NOTES['off_target']."""
    return []


def simulate_off_targets(
    n_guides: int = 40,
    per_guide: int = 25,
    nuclease: str = "SpCas9",
    max_mismatches: int = 5,
    seed: int = 0,
    noise: float = 0.03,
    reference: Optional[str] = None,
) -> List[OffTargetRecord]:
    """Generate guide/off-target pairs with a controlled mismatch distribution.

    With `reference` set to a real sequence, guides are drawn from that sequence
    rather than invented, which is what makes the simulated tier worth anything:
    the guides are real substrate even though the cleavage values are modelled.
    """
    rng = np.random.default_rng(seed)
    spec = load_nuclease_table().get(nuclease)
    if spec is None:
        raise ValueError(f"unknown nuclease {nuclease!r}; not in the curated table")
    length = int(spec["spacer_len"])
    seed_len = int(spec["seed_len"])
    pam_side = str(spec["pam_side"])
    motif = str(spec["pam_motif"])

    ref = _require_acgt(reference, "reference", allow_empty=True) if reference else ""
    rows: List[OffTargetRecord] = []

    for g in range(int(n_guides)):
        if ref and len(ref) > length:
            start = int(rng.integers(0, len(ref) - length))
            guide = ref[start : start + length]
            locus = f"reference:{start}-{start + length}"
        else:
            guide = "".join(ALPHABET[i] for i in rng.integers(0, 4, size=length))
            locus = "synthetic"

        for j in range(int(per_guide)):
            k = int(rng.integers(0, int(max_mismatches) + 1))
            target = list(guide)
            if k:
                sites = rng.choice(length, size=k, replace=False)
                for s in sites:
                    alts = [b for b in ALPHABET if b != guide[s]]
                    target[s] = alts[int(rng.integers(0, 3))]
            target = "".join(target)

            # PAM: mostly satisfies the motif, sometimes does not
            if rng.random() < 0.75:
                pam = _random_matching_pam(motif, rng)
            else:
                pam = "".join(ALPHABET[i] for i in rng.integers(0, 4, size=len(motif)))

            base = seed_weighted_off_target_score(
                guide, target, seed_len=seed_len, pam_side=pam_side,
                pam=pam, pam_motif=motif,
            )
            cleav = float(np.clip(base + rng.normal(0.0, noise), 0.0, 1.0))
            rows.append(OffTargetRecord(
                record_id=f"ot:{nuclease}:{seed}:{g}:{j}",
                nuclease=nuclease,
                guide=guide,
                target=target,
                pam=pam,
                cleavage=cleav,
                tier=Tier.SIMULATED,
                source="simulated:seed_weighted_penalty",
                seed_len=seed_len,
                pam_side=pam_side,
                locus=locus,
                group=guide,
                meta={"scorer": "seed_weighted_off_target_score", "substrate":
                      "reference" if ref else "synthetic"},
            ))
    return rows


def _random_matching_pam(motif: str, rng: np.random.Generator) -> str:
    from .biokernel import AMBIGUITY
    out = []
    for m in _clean(motif):
        options = AMBIGUITY.get(m, ALPHABET)
        out.append(options[int(rng.integers(0, len(options)))])
    return "".join(out)


# --------------------------------------------------------------------------- #
# Base editing
# --------------------------------------------------------------------------- #

#: Editor classes and the transition each installs (Zheng et al. 2024).
EDITOR_CLASSES: Dict[str, Dict[str, str]] = {
    "CBE": {"from": "C", "to": "T", "description": "cytosine base editor, C-G to T-A"},
    "ABE": {"from": "A", "to": "G", "description": "adenine base editor, A-T to G-C"},
    "CGBE": {"from": "C", "to": "G", "description": "C-G to G-C transversion editor"},
}


@dataclass
class BaseEditRecord:
    """One editable position within a protospacer, for one editor class.

    Positions are 1-based with position 1 the first protospacer nucleotide, which
    is the convention Zheng et al. 2024 state when they place the PAM at 21-23
    and the activity window at 4-8.
    """

    record_id: str
    protospacer: str
    pam: str
    editor_class: str
    target_position: int
    edit_fraction: float
    tier: str
    source: str = ""
    nuclease: str = "SpCas9"
    bystander_count: int = 0
    weight: float = 1.0
    group: str = ""
    meta: Dict[str, str] = field(default_factory=dict)

    scale = SCALES["edit_fraction"]
    window: Tuple[int, int] = BASE_EDIT_WINDOW

    def __post_init__(self) -> None:
        self.protospacer = _require_acgt(self.protospacer, "protospacer")
        self.pam = _require_acgt(self.pam, "pam", allow_empty=True)
        _require_tier(self.tier)
        if self.editor_class not in EDITOR_CLASSES:
            raise ValueError(
                f"unknown editor_class {self.editor_class!r}; "
                f"expected one of {sorted(EDITOR_CLASSES)}"
            )
        self.target_position = int(self.target_position)
        if not 1 <= self.target_position <= len(self.protospacer):
            raise ValueError(
                f"target_position {self.target_position} outside protospacer "
                f"of length {len(self.protospacer)}"
            )
        expected = EDITOR_CLASSES[self.editor_class]["from"]
        actual = self.protospacer[self.target_position - 1]
        if actual != expected:
            raise ValueError(
                f"{self.editor_class} edits {expected}, but position "
                f"{self.target_position} holds {actual}"
            )
        self.edit_fraction = self.scale.validate(self.edit_fraction)
        if int(self.bystander_count) < 0:
            raise ValueError("bystander_count cannot be negative")
        self.bystander_count = int(self.bystander_count)
        if not self.group:
            self.group = self.protospacer

    @property
    def in_window(self) -> bool:
        lo, hi = self.window
        return lo <= self.target_position <= hi

    @property
    def editable_positions(self) -> Tuple[int, ...]:
        """Every position in the protospacer holding this editor's substrate."""
        base = EDITOR_CLASSES[self.editor_class]["from"]
        return tuple(i + 1 for i, b in enumerate(self.protospacer) if b == base)

    @property
    def in_window_substrate(self) -> Tuple[int, ...]:
        lo, hi = self.window
        return tuple(p for p in self.editable_positions if lo <= p <= hi)

    def as_dict(self) -> Dict[str, object]:
        d = asdict(self)
        d.update({
            "in_window": self.in_window,
            "n_editable": len(self.editable_positions),
            "n_editable_in_window": len(self.in_window_substrate),
            "scale": self.scale.key,
        })
        return d


def curated_base_edit_records() -> List[BaseEditRecord]:
    """Window geometry, not efficiencies.

    Zheng et al. 2024 give the window as positions 4-8 but no per-position
    efficiency table, so the curated tier here encodes the geometry only: a
    position inside the window is marked active at a nominal level, one outside
    it at a low level. These are structural priors, flagged as such in `units`
    via meta, and should be outweighed by any supplied real data.
    """
    lo, hi = BASE_EDIT_WINDOW
    proto = "GCACACAAAGCCCTTTCACA"   # synthetic, carries both A and C in and out of window
    rows: List[BaseEditRecord] = []
    for cls, info in EDITOR_CLASSES.items():
        base = info["from"]
        for pos, b in enumerate(proto, start=1):
            if b != base:
                continue
            inside = lo <= pos <= hi
            rows.append(BaseEditRecord(
                record_id=f"curated:be:{cls}:{pos}",
                protospacer=proto,
                pam="AGG",
                editor_class=cls,
                target_position=pos,
                edit_fraction=0.55 if inside else 0.05,
                tier=Tier.CURATED,
                source="zheng2024:s41392-024-01750-2",
                group=f"{cls}|window_geometry",
                meta={
                    "kind": "window_geometry_prior",
                    "window": f"{lo}-{hi}",
                    "in_window": str(inside),
                },
            ))
    return rows


def simulate_base_edits(
    n: int = 500,
    editor_class: str = "ABE",
    seed: int = 0,
    noise: float = 0.04,
) -> List[BaseEditRecord]:
    """Simulate per-position editing with a window-shaped efficiency profile.

    Efficiency falls off smoothly either side of the centre of the 4-8 window,
    and drops further with the number of competing in-window substrates, which
    is a crude stand-in for bystander competition.
    """
    if editor_class not in EDITOR_CLASSES:
        raise ValueError(f"unknown editor_class {editor_class!r}")
    rng = np.random.default_rng(seed)
    base = EDITOR_CLASSES[editor_class]["from"]
    lo, hi = BASE_EDIT_WINDOW
    centre = (lo + hi) / 2.0
    rows: List[BaseEditRecord] = []
    attempts = 0

    while len(rows) < int(n) and attempts < int(n) * 50:
        attempts += 1
        proto = "".join(ALPHABET[i] for i in rng.integers(0, 4, size=20))
        sites = [i + 1 for i, b in enumerate(proto) if b == base]
        if not sites:
            continue
        pos = int(sites[int(rng.integers(0, len(sites)))])
        in_window = [p for p in sites if lo <= p <= hi]
        proximity = math.exp(-((pos - centre) ** 2) / (2 * 1.6 ** 2))
        competition = 1.0 / (1.0 + 0.45 * max(0, len(in_window) - 1))
        eff = float(np.clip(proximity * competition + rng.normal(0.0, noise), 0.0, 1.0))
        rows.append(BaseEditRecord(
            record_id=f"sim:be:{editor_class}:{seed}:{len(rows)}",
            protospacer=proto,
            pam=_random_matching_pam("NGG", rng),
            editor_class=editor_class,
            target_position=pos,
            edit_fraction=eff,
            tier=Tier.SIMULATED,
            source="simulated:window_profile",
            bystander_count=max(0, len(in_window) - 1),
            group=proto,
            meta={"scorer": "window_profile"},
        ))
    return rows


# --------------------------------------------------------------------------- #
# Prime editing
# --------------------------------------------------------------------------- #

#: Prime-editor architectures as the review describes them. Structure only; no
#: efficiency values, for the reason in NO_CURATED_NOTES['prime_edit'].
PRIME_EDITOR_SYSTEMS: Dict[str, Dict[str, object]] = {
    "PE1": {
        "architecture": "Cas9 nickase fused to wild-type MMLV reverse transcriptase",
        "extra_nick": False,
        "source": "zheng2024:s41392-024-01750-2",
    },
    "PE2": {
        "architecture": "Cas9 nickase fused to an engineered MMLV reverse transcriptase",
        "extra_nick": False,
        "relative_to_pe1": "roughly 3-fold higher editing efficiency as reported",
        "source": "zheng2024:s41392-024-01750-2",
    },
    "PE3": {
        "architecture": "PE2 protein with pegRNA plus an additional nicking sgRNA",
        "extra_nick": True,
        "source": "zheng2024:s41392-024-01750-2",
    },
}

EDIT_TYPES = ("substitution", "insertion", "deletion")


@dataclass
class PrimeEditRecord:
    """A pegRNA-directed edit: three sequence fields, not one.

    This is the schema that could not be a column on the nuclease record. A
    pegRNA carries a spacer that directs nicking, a primer binding site that
    anneals to the nicked strand, and a reverse-transcription template that
    encodes the edit. All three are validated independently.
    """

    record_id: str
    spacer: str
    primer_binding_site: str
    rt_template: str
    edit_type: str
    edit_length: int
    efficiency: float
    tier: str
    source: str = ""
    pe_system: str = "PE2"
    nick_offset: Optional[int] = None
    pam: str = ""
    weight: float = 1.0
    group: str = ""
    meta: Dict[str, str] = field(default_factory=dict)

    scale = SCALES["edit_fraction"]

    def __post_init__(self) -> None:
        self.spacer = _require_acgt(self.spacer, "spacer")
        self.primer_binding_site = _require_acgt(self.primer_binding_site, "primer_binding_site")
        self.rt_template = _require_acgt(self.rt_template, "rt_template")
        self.pam = _require_acgt(self.pam, "pam", allow_empty=True)
        _require_tier(self.tier)
        if self.edit_type not in EDIT_TYPES:
            raise ValueError(f"edit_type must be one of {EDIT_TYPES}, got {self.edit_type!r}")
        if self.pe_system not in PRIME_EDITOR_SYSTEMS:
            raise ValueError(
                f"unknown pe_system {self.pe_system!r}; "
                f"expected one of {sorted(PRIME_EDITOR_SYSTEMS)}"
            )
        self.edit_length = int(self.edit_length)
        if self.edit_length < 0:
            raise ValueError("edit_length cannot be negative")
        if self.edit_type == "substitution" and self.edit_length < 1:
            raise ValueError("a substitution must change at least one base")
        if self.pe_system == "PE3" and self.nick_offset is None:
            raise ValueError("PE3 carries a second nick; nick_offset is required")
        if self.pe_system != "PE3" and self.nick_offset is not None:
            raise ValueError(f"{self.pe_system} takes no second nick; nick_offset must be None")
        self.efficiency = self.scale.validate(self.efficiency)
        if not self.group:
            self.group = self.spacer

    @property
    def extension_length(self) -> int:
        """Total 3' extension: primer binding site plus RT template."""
        return len(self.primer_binding_site) + len(self.rt_template)

    @property
    def pbs_gc(self) -> float:
        return gc_fraction(self.primer_binding_site)

    def as_dict(self) -> Dict[str, object]:
        d = asdict(self)
        d.update({
            "extension_length": self.extension_length,
            "pbs_length": len(self.primer_binding_site),
            "rt_template_length": len(self.rt_template),
            "pbs_gc": self.pbs_gc,
            "scale": self.scale.key,
        })
        return d


def curated_prime_edit_records() -> List[PrimeEditRecord]:
    """Empty by design. See NO_CURATED_NOTES['prime_edit']."""
    return []


# --------------------------------------------------------------------------- #
# Detection
# --------------------------------------------------------------------------- #

ANALYTE_CLASSES = ("ssDNA", "dsDNA", "RNA", "miRNA")
AMPLIFICATION = ("none", "RPA", "RT-RPA", "autocatalytic")
READOUTS = ("fluorescence", "lateral_flow")


@dataclass
class DetectionRecord:
    """An assay sensitivity, on a log10-molar scale.

    Not comparable with a 0-1 activity, which is the whole reason this is a
    separate record type. `lod_molar` is stored as given and `log10_lod` derived;
    lower is better, and `DatasetRegistry` knows that from the scale's direction.

    Reagent concentrations are not fields here. The source paper states them;
    carrying them would make this a protocol record, which rule 11 forbids.
    """

    record_id: str
    analyte_class: str
    analyte_name: str
    lod_molar: float
    tier: str
    system: str = "SCas9"
    amplification: str = "none"
    readout: str = "fluorescence"
    pam_dependent: bool = True
    cis_cleavage: bool = True
    time_minutes: Optional[int] = None
    source: str = ""
    weight: float = 1.0
    group: str = ""
    meta: Dict[str, str] = field(default_factory=dict)

    scale = SCALES["log10_molar_lod"]

    def __post_init__(self) -> None:
        _require_tier(self.tier)
        if self.analyte_class not in ANALYTE_CLASSES:
            raise ValueError(
                f"analyte_class must be one of {ANALYTE_CLASSES}, got {self.analyte_class!r}"
            )
        if self.amplification not in AMPLIFICATION:
            raise ValueError(
                f"amplification must be one of {AMPLIFICATION}, got {self.amplification!r}"
            )
        if self.readout not in READOUTS:
            raise ValueError(f"readout must be one of {READOUTS}, got {self.readout!r}")
        self.lod_molar = float(self.lod_molar)
        if self.lod_molar <= 0:
            raise ValueError("lod_molar must be positive; it is a concentration")
        self.log10_lod = self.scale.validate(math.log10(self.lod_molar))
        if self.time_minutes is not None and int(self.time_minutes) <= 0:
            raise ValueError("time_minutes must be positive when given")
        if not self.group:
            self.group = f"{self.system}|{self.analyte_class}"

    @property
    def sensitivity_label(self) -> str:
        """Human-readable magnitude: aM, fM, pM, nM."""
        for exponent, name in ((-18, "aM"), (-15, "fM"), (-12, "pM"), (-9, "nM"), (-6, "uM")):
            if self.lod_molar < 10 ** (exponent + 3):
                return f"{self.lod_molar / (10 ** exponent):g} {name}"
        return f"{self.lod_molar:g} M"

    def as_dict(self) -> Dict[str, object]:
        d = asdict(self)
        d.update({
            "log10_lod": self.log10_lod,
            "sensitivity_label": self.sensitivity_label,
            "scale": self.scale.key,
        })
        return d


def curated_detection_records() -> List[DetectionRecord]:
    """Six limits of detection transcribed from Yin et al. 2026.

    This is the one curated tier in this module built from reported numbers
    rather than structural priors. Each value is a limit of detection as the
    paper states it; the approximate ones are marked in meta.
    """
    src = "yin2026:s41467-026-79722-z"
    rows = [
        DetectionRecord(
            record_id="curated:det:ssdna_direct",
            analyte_class="ssDNA", analyte_name="target ssDNA",
            lod_molar=10e-12, tier=Tier.CURATED, system="SCas9",
            amplification="none", readout="fluorescence",
            pam_dependent=False, cis_cleavage=False, time_minutes=30,
            source=src, meta={"approximate": "true", "as_reported": "~10 pM"},
        ),
        DetectionRecord(
            record_id="curated:det:mirna_direct",
            analyte_class="miRNA", analyte_name="miR-21",
            lod_molar=2.2e-12, tier=Tier.CURATED, system="SCas9",
            amplification="none", readout="fluorescence",
            pam_dependent=False, cis_cleavage=False, time_minutes=30,
            source=src, meta={"approximate": "false", "as_reported": "2.2 pM"},
        ),
        DetectionRecord(
            record_id="curated:det:viral_rna_direct",
            analyte_class="RNA", analyte_name="HIV / SARS-CoV-2 RNA substrate",
            lod_molar=10e-12, tier=Tier.CURATED, system="SCas9",
            amplification="none", readout="fluorescence",
            pam_dependent=False, cis_cleavage=False,
            source=src, meta={"approximate": "true", "as_reported": "~10 pM"},
        ),
        DetectionRecord(
            record_id="curated:det:dsdna_rpa",
            analyte_class="dsDNA", analyte_name="double-stranded DNA target",
            lod_molar=1e-18, tier=Tier.CURATED, system="SCas9-RPA",
            amplification="RPA", readout="fluorescence",
            pam_dependent=False, cis_cleavage=False,
            source=src, meta={"approximate": "false", "as_reported": "1 aM",
                              "note": "lambda exonuclease makes dsDNA detection PAM-independent"},
        ),
        DetectionRecord(
            record_id="curated:det:sars2_rtrpa_lateral_flow",
            analyte_class="RNA", analyte_name="SARS-CoV-2 RNA",
            lod_molar=10e-18, tier=Tier.CURATED, system="SCas9-RT-RPA",
            amplification="RT-RPA", readout="lateral_flow",
            pam_dependent=False, cis_cleavage=False, time_minutes=10,
            source=src, meta={"approximate": "false", "as_reported": "10 aM"},
        ),
        DetectionRecord(
            record_id="curated:det:mir21_autocatalytic",
            analyte_class="miRNA", analyte_name="miR-21",
            lod_molar=0.1e-18, tier=Tier.CURATED, system="SCas9-autocatalytic",
            amplification="autocatalytic", readout="fluorescence",
            pam_dependent=False, cis_cleavage=False,
            source=src, meta={"approximate": "false", "as_reported": "0.1 aM",
                              "note": "toehold-regulated circuit, no conventional amplification"},
        ),
    ]
    return rows


# --------------------------------------------------------------------------- #
# Registry
# --------------------------------------------------------------------------- #

class DatasetRegistry:
    """One provenance and split discipline across every record schema.

    The registry holds named collections, each with a declared scale, and
    refuses operations that would mix scales. `split` is group-disjoint per
    collection, using the same stable-hash assignment as HybridDataset, so a
    guide or a variant never straddles a train/test line in any schema.
    """

    def __init__(self) -> None:
        self._collections: Dict[str, List[object]] = {}
        self._scales: Dict[str, Scale] = {}
        self._notes: Dict[str, str] = {}

    # -- registration ------------------------------------------------------- #

    def register(self, name: str, records: Iterable[object], note: str = "") -> "DatasetRegistry":
        rows = list(records)
        if not rows:
            # An empty collection is legitimate and often the honest answer, but
            # it must declare why, so a later reader does not mistake it for a
            # bug or for an absence of the phenomenon.
            if not note:
                raise ValueError(
                    f"collection {name!r} is empty; pass `note` saying why "
                    f"(see NO_CURATED_NOTES)"
                )
            self._collections[name] = []
            self._notes[name] = note
            return self

        scales = {getattr(r, "scale") for r in rows}
        if len(scales) != 1:
            raise ValueError(
                f"collection {name!r} mixes scales {sorted(s.key for s in scales)}; "
                f"register one schema per collection"
            )
        self._collections[name] = rows
        self._scales[name] = next(iter(scales))
        if note:
            self._notes[name] = note
        return self

    # -- access ------------------------------------------------------------- #

    def __len__(self) -> int:
        return sum(len(v) for v in self._collections.values())

    def names(self) -> List[str]:
        return sorted(self._collections)

    def get(self, name: str) -> List[object]:
        if name not in self._collections:
            raise KeyError(f"no collection {name!r}; have {self.names()}")
        return list(self._collections[name])

    def scale(self, name: str) -> Optional[Scale]:
        return self._scales.get(name)

    def note(self, name: str) -> str:
        return self._notes.get(name, "")

    # -- discipline --------------------------------------------------------- #

    def assert_comparable(self, *names: str) -> Scale:
        """Raise unless every named collection shares one scale.

        Call this before any operation that pools values across collections.
        """
        if not names:
            raise ValueError("name at least one collection")
        scales = set()
        for n in names:
            if n not in self._collections:
                raise KeyError(f"no collection {n!r}; have {self.names()}")
            s = self._scales.get(n)
            if s is None:
                raise ValueError(f"collection {n!r} is empty and declares no scale")
            scales.add(s)
        if len(scales) > 1:
            raise ValueError(
                "refusing to pool collections on different scales: "
                + ", ".join(f"{n}={self._scales[n].key}" for n in names)
            )
        return next(iter(scales))

    def value_of(self, record: object) -> float:
        """The scale-bearing value of a record, whatever its schema."""
        for attr in ("cleavage", "edit_fraction", "efficiency", "log10_lod", "activity"):
            if hasattr(record, attr):
                return float(getattr(record, attr))
        raise TypeError(f"{type(record).__name__} carries no recognised value field")

    # -- views -------------------------------------------------------------- #

    def counts(self) -> Dict[str, Dict[str, int]]:
        out: Dict[str, Dict[str, int]] = {}
        for name, rows in self._collections.items():
            per = {t: 0 for t in Tier.ALL}
            for r in rows:
                per[getattr(r, "tier")] += 1
            out[name] = per
        return out

    def provenance(self) -> Dict[str, object]:
        report: Dict[str, object] = {}
        for name, rows in self._collections.items():
            entry: Dict[str, object] = {
                "n": len(rows),
                "scale": self._scales[name].key if name in self._scales else None,
                "note": self._notes.get(name, ""),
            }
            if rows:
                entry["tiers"] = {
                    t: sum(1 for r in rows if getattr(r, "tier") == t)
                    for t in Tier.ALL
                    if any(getattr(r, "tier") == t for r in rows)
                }
                entry["sources"] = sorted({getattr(r, "source", "") for r in rows} - {""})
                vals = [self.value_of(r) for r in rows]
                entry["value_range"] = [float(min(vals)), float(max(vals))]
                entry["direction"] = self._scales[name].direction
            report[name] = entry
        report["notice"] = SIMULATION_NOTICE
        return report

    def split(
        self, name: str, test_fraction: float = 0.25, seed: int = 0,
    ) -> Tuple[List[object], List[object]]:
        """Group-disjoint split of one collection."""
        rows = self.get(name)
        if not 0.0 < test_fraction < 1.0:
            raise ValueError("test_fraction must lie strictly between 0 and 1")
        buckets: Dict[str, List[object]] = {}
        for r in rows:
            buckets.setdefault(f"{getattr(r, 'tier')}|{getattr(r, 'group')}", []).append(r)
        train, test = [], []
        for key, group_rows in sorted(buckets.items()):
            frac = (_stable_hash(name, key, str(seed)) % 10_000) / 10_000.0
            (test if frac < test_fraction else train).extend(group_rows)
        return train, test

    # -- io ----------------------------------------------------------------- #

    def to_csv(self, name: str, path: str) -> str:
        rows = self.get(name)
        if not rows:
            raise ValueError(f"collection {name!r} is empty: {self.note(name)}")
        dicts = [r.as_dict() for r in rows]
        fields: List[str] = []
        for d in dicts:
            for k in d:
                if k not in fields:
                    fields.append(k)
        with open(path, "w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
            writer.writeheader()
            for d in dicts:
                writer.writerow({k: _flatten(v) for k, v in d.items()})
        return path

    def curated_absent_by_design(self) -> Dict[str, str]:
        """Collections whose CURATED tier is absent for a stated reason.

        Distinct from `empty_by_design`, which lists collections that hold no
        records at all. A collection can be well populated and still have no
        curated tier: `off_target` carries a thousand simulated rows and zero
        curated ones, because no off-target call set exists in the source
        papers. Reporting only `empty_by_design` lets a reader conclude there
        is one honest absence when there are two.
        """
        out: Dict[str, str] = {}
        for name, rows in self._collections.items():
            curated = sum(1 for r in rows if getattr(r, "tier", None) == Tier.CURATED)
            if curated == 0 and name in NO_CURATED_NOTES:
                out[name] = NO_CURATED_NOTES[name]
        return out

    def summary(self) -> Dict[str, object]:
        return {
            "collections": self.names(),
            "total_records": len(self),
            "counts": self.counts(),
            "empty_by_design": {n: self._notes[n] for n in self._collections
                                if not self._collections[n]},
            "curated_absent_by_design": self.curated_absent_by_design(),
            "notice": SIMULATION_NOTICE,
        }


def _flatten(v: object) -> object:
    if isinstance(v, dict):
        return ";".join(f"{k}={x}" for k, x in v.items())
    if isinstance(v, (list, tuple)):
        return ";".join(str(x) for x in v)
    return v


def build_registry(
    reference: Optional[str] = None,
    seed: int = 0,
    n_off_target_guides: int = 40,
    n_base_edits: int = 400,
) -> DatasetRegistry:
    """Assemble every schema in this module under one registry."""
    reg = DatasetRegistry()
    reg.register(
        "off_target",
        simulate_off_targets(n_guides=n_off_target_guides, seed=seed, reference=reference),
        note=NO_CURATED_NOTES["off_target"],
    )
    reg.register(
        "base_edit",
        curated_base_edit_records()
        + simulate_base_edits(n=n_base_edits, editor_class="ABE", seed=seed)
        + simulate_base_edits(n=n_base_edits, editor_class="CBE", seed=seed + 1),
    )
    reg.register("prime_edit", curated_prime_edit_records(),
                 note=NO_CURATED_NOTES["prime_edit"])
    reg.register("detection", curated_detection_records())
    return reg
