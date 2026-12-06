"""Load measured sequence-activity data into the supplied tier.

The curated tier holds 36 transcribed qualitative levels. Cheng et al. 2026
measured 114,277 variants across the NNAN PAM families, and their Source Data
file would move this dataset from a simulator with a reading aid to something
fitted on real measurements. That file is the single largest gap here.

This module does not know that file's layout, and does not guess. Column names
are supplied by the caller, every row is validated, and a row that cannot be
read is refused with a reason rather than coerced. Two failure modes are worth
naming because they are the ones that quietly corrupt a dataset:

  * **Silent rescaling.** Measured activity rarely arrives on 0-1. Rescaling it
    without being told how is how a measurement becomes a number nobody can
    trace. `scale` must be given explicitly; there is no default.
  * **Silent tier promotion.** Anything read here is SUPPLIED, never CURATED.
    A measurement the operator made is not a claim a paper published, and the
    fusion weights differ (4.0 against 8.0).

Nothing here reaches the network. The file is obtained by the operator.
"""

from __future__ import annotations

import csv
import math
import os
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

from .biokernel import (
    SLUGCAS9_LIBRARY_POSITIONS,
    HybridDataset,
    SequenceActivityRecord,
    Tier,
    _clean,
    pam_family,
)

__all__ = ["ColumnMap", "LoadReport", "load_supplied_activity", "SCALES_SUPPORTED"]

#: How a source column is mapped onto the 0-1 activity scale. No default: the
#: caller states which, because guessing is the failure mode.
SCALES_SUPPORTED = ("already_unit", "minmax", "divide", "log10_then_minmax")


@dataclass
class ColumnMap:
    """Which columns in the operator's file mean what.

    `variant` may hold either the five residues as a bare string ("GRRCR") or
    slash notation ("N984G/S985R/..."). `pam` may be a concrete PAM or a family.
    """

    activity: str
    protospacer: Optional[str] = None
    pam: Optional[str] = None
    variant: Optional[str] = None
    nuclease: Optional[str] = None
    record_id: Optional[str] = None
    default_protospacer: str = ""
    default_nuclease: str = "SlugCas9"

    def required(self) -> List[str]:
        return [c for c in (self.activity, self.protospacer, self.pam,
                            self.variant, self.nuclease, self.record_id) if c]


@dataclass
class LoadReport:
    """What the load actually did. Refusals carry reasons, not counts alone."""

    path: str = ""
    rows_read: int = 0
    accepted: int = 0
    refused: int = 0
    refusals: List[Tuple[int, str]] = field(default_factory=list)
    scale: str = ""
    scale_detail: Dict[str, float] = field(default_factory=dict)
    pam_families_seen: Dict[str, int] = field(default_factory=dict)
    activity_range_in: Tuple[float, float] = (0.0, 0.0)
    activity_range_out: Tuple[float, float] = (0.0, 0.0)

    def as_dict(self) -> Dict[str, object]:
        return {
            "path": os.path.basename(self.path),
            "rows_read": self.rows_read,
            "accepted": self.accepted,
            "refused": self.refused,
            "refusal_sample": self.refusals[:10],
            "scale": self.scale,
            "scale_detail": self.scale_detail,
            "pam_families_seen": self.pam_families_seen,
            "activity_range_in": list(self.activity_range_in),
            "activity_range_out": list(self.activity_range_out),
            "tier": Tier.SUPPLIED,
            "note": "Rows enter the supplied tier (weight 4.0), never curated (8.0).",
        }


def _rescale(values: List[float], scale: str, divisor: Optional[float]
             ) -> Tuple[List[float], Dict[str, float]]:
    if scale == "already_unit":
        bad = [v for v in values if not 0.0 <= v <= 1.0]
        if bad:
            raise ValueError(
                f"scale 'already_unit' but {len(bad)} values fall outside [0, 1] "
                f"(e.g. {bad[0]}); choose 'minmax' or 'divide' instead")
        return values, {}
    if scale == "divide":
        if not divisor or divisor <= 0:
            raise ValueError("scale 'divide' needs a positive divisor")
        return [v / divisor for v in values], {"divisor": float(divisor)}
    if scale in ("minmax", "log10_then_minmax"):
        vals = values
        detail: Dict[str, float] = {}
        if scale == "log10_then_minmax":
            if any(v <= 0 for v in vals):
                raise ValueError("log10 scaling needs every value strictly positive")
            vals = [math.log10(v) for v in vals]
            detail["log10"] = 1.0
        lo, hi = min(vals), max(vals)
        if hi == lo:
            raise ValueError("every value is identical; min-max scaling is undefined")
        detail.update({"min": float(lo), "max": float(hi)})
        return [(v - lo) / (hi - lo) for v in vals], detail
    raise ValueError(f"unknown scale {scale!r}; expected one of {SCALES_SUPPORTED}")


def load_supplied_activity(
    path: str,
    columns: ColumnMap,
    scale: str,
    divisor: Optional[float] = None,
    delimiter: Optional[str] = None,
    source: str = "",
    limit: Optional[int] = None,
) -> Tuple[HybridDataset, LoadReport]:
    """Read measured activity into a supplied-tier HybridDataset.

    Raises before reading any row if a named column is absent, so a typo fails
    loudly rather than producing an empty dataset.
    """
    if scale not in SCALES_SUPPORTED:
        raise ValueError(f"scale must be one of {SCALES_SUPPORTED}, got {scale!r}")
    if not os.path.exists(path):
        raise FileNotFoundError(path)

    if delimiter is None:
        delimiter = "\t" if path.lower().endswith((".tsv", ".tab", ".txt")) else ","

    report = LoadReport(path=path, scale=scale)
    rows: List[Dict[str, str]] = []
    with open(path, newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)
        header = reader.fieldnames or []
        missing = [c for c in columns.required() if c not in header]
        if missing:
            raise ValueError(
                f"columns absent from {os.path.basename(path)}: {missing}; "
                f"file has {header[:12]}")
        for row in reader:
            rows.append(row)
            if limit and len(rows) >= int(limit):
                break
    report.rows_read = len(rows)
    if not rows:
        return HybridDataset(), report

    # read activity first, so scaling is decided over the whole column
    raw: List[float] = []
    keep: List[Dict[str, str]] = []
    for i, row in enumerate(rows, start=2):          # line 1 is the header
        try:
            raw.append(float(str(row[columns.activity]).strip()))
            keep.append(row)
        except (TypeError, ValueError):
            report.refused += 1
            report.refusals.append((i, f"activity {row.get(columns.activity)!r} is not a number"))
    if not raw:
        return HybridDataset(), report

    report.activity_range_in = (min(raw), max(raw))
    scaled, detail = _rescale(raw, scale, divisor)
    report.scale_detail = detail
    report.activity_range_out = (min(scaled), max(scaled))

    ds = HybridDataset()
    src = source or f"supplied:{os.path.basename(path)}"
    for i, (row, act) in enumerate(zip(keep, scaled)):
        proto = _clean(row[columns.protospacer]) if columns.protospacer else columns.default_protospacer
        pam = _clean(row[columns.pam]) if columns.pam else ""
        variant = str(row[columns.variant]).strip() if columns.variant else ""
        if variant and "/" not in variant and len(variant) == len(SLUGCAS9_LIBRARY_POSITIONS):
            variant = "/".join(f"{r}{p}" for r, p in
                               zip(variant.upper(), SLUGCAS9_LIBRARY_POSITIONS))
        nuclease = (str(row[columns.nuclease]).strip() if columns.nuclease
                    else columns.default_nuclease)
        rid = (str(row[columns.record_id]).strip() if columns.record_id
               else f"supplied:{os.path.basename(path)}:{i}")
        try:
            rec = SequenceActivityRecord(
                record_id=rid, nuclease=nuclease, protospacer=proto, pam=pam,
                activity=float(min(1.0, max(0.0, act))), tier=Tier.SUPPLIED,
                source=src, variant=variant, units="measured_rescaled",
                group=variant or proto,
                meta={"scale": scale, "raw_activity": str(raw[i])},
            )
        except ValueError as exc:
            report.refused += 1
            report.refusals.append((i + 2, str(exc)))
            continue
        ds.add(rec)
        report.accepted += 1
        fam = rec.pam_family
        report.pam_families_seen[fam] = report.pam_families_seen.get(fam, 0) + 1

    return ds, report
