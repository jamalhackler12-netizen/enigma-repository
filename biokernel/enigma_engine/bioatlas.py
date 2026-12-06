"""Addressable combinatorial space and atlas layers for the Enigma Engine bio kernel.

The spaces this engine reasons about are too large to hold. The 5NNK SlugCas9
library alone is 32^5 = 33,554,432 at DNA level; pair one variant with every
20-nt protospacer and it is 4^20 = 1,099,511,627,776; extend the library from 5
mutable residues to 33, each in one of 33 states (32 NNK codons plus the
unmutated wild type), and it is 33^33 = 1.29e50.

None of that is storable. 33^33 bytes is about the atom count of the Earth, and
enumerating it at a billion cells a second would take 3e23 times the age of the
universe. So this module does not store spaces. It addresses them:

    * exact cardinality in Python big integers, never a float;
    * O(n_axes) mixed-radix decode from an integer index to a concrete cell;
    * deterministic scoring on demand, so any cell is computable and no cell is
      kept;
    * locality as a first-class operation, because a Hamming ball is the only
      workable handle on a space of this size (radius 3 around one point in
      33^33 is 1.79e8 cells -- scannable; radius 5 is 8.0e12 -- the edge);
    * a CoverageLedger that reports the true fraction of a space touched, so a
      large index space is never mistaken for a large dataset.

Over the space sit the reference layers, in the senses the words usually carry:

    Lexicon       a dictionary: controlled terms, definitions, synonyms.
    Almanac       a table of transcribed constants, each with its source.
    Catalog       a card catalog: works, what was taken from each, and a
                  cross-reference index from term to work.
    Circumference the declared scope -- what the nine papers delimit. A query
                  outside it is answered with a verdict that says so rather
                  than silently treated as in scope.

Simulation for teaching and research planning. Addressing a cell is arithmetic;
the activity attached to it is model output, not a measurement.
"""

from __future__ import annotations

import hashlib
import itertools
import math
from dataclasses import dataclass, field
from typing import Dict, Iterable, Iterator, List, Optional, Sequence, Tuple

from .biokernel import (
    ALPHABET,
    BASE_EDIT_WINDOW,
    PAM_FAMILIES,
    SIMULATION_NOTICE,
    SLUGCAS9_LIBRARY_POSITIONS,
    SLUGCAS9_PAM_PREFERENCES,
)

__all__ = [
    "AA20",
    "NNK_CODONS",
    "WILDTYPE_STATE",
    "Axis",
    "CombinatorialSpace",
    "CoverageLedger",
    "Lexicon",
    "Almanac",
    "Catalog",
    "Work",
    "Circumference",
    "Verdict",
    "nnk_codon_axis",
    "residue_axis",
    "pam_family_axis",
    "protospacer_axis",
    "library_space",
    "extended_library_space",
    "variant_pam_protospacer_space",
    "translate_nnk",
    "ATLAS_LEXICON",
    "ATLAS_ALMANAC",
    "ATLAS_CATALOG",
    "PAPER_CIRCUMFERENCE",
]


# --------------------------------------------------------------------------- #
# Alphabets
# --------------------------------------------------------------------------- #

AA20 = "ACDEFGHIKLMNPQRSTVWY"

#: NNK: any base, any base, then G or T. 4 * 4 * 2 = 32 codons. NNK covers all
#: twenty amino acids with exactly one stop codon, TAG.
NNK_CODONS: Tuple[str, ...] = tuple(
    a + b + c for a in ALPHABET for b in ALPHABET for c in "GT"
)

#: The 33rd state of an extended library position: unmutated.
WILDTYPE_STATE = "wt"

_CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def translate_nnk(codon: str) -> str:
    """Translate one codon; '*' for a stop. Raises on a codon outside NNK."""
    codon = codon.upper()
    if codon not in NNK_CODONS:
        raise ValueError(f"{codon!r} is not an NNK codon (third base must be G or T)")
    return _CODON_TABLE[codon]


# --------------------------------------------------------------------------- #
# Axes and spaces
# --------------------------------------------------------------------------- #

@dataclass(frozen=True)
class Axis:
    """One dimension of a combinatorial space.

    An axis is `repeat` independent slots, each taking one of `states` labels.
    Its own cardinality is len(states) ** repeat, which stays an exact int.
    """

    name: str
    states: Tuple[str, ...]
    repeat: int = 1
    description: str = ""

    def __post_init__(self) -> None:
        if not self.states:
            raise ValueError(f"axis {self.name!r} needs at least one state")
        if len(set(self.states)) != len(self.states):
            raise ValueError(f"axis {self.name!r} has duplicate states")
        if int(self.repeat) < 1:
            raise ValueError(f"axis {self.name!r} needs repeat >= 1")

    @property
    def radix(self) -> int:
        return len(self.states)

    @property
    def size(self) -> int:
        return self.radix ** int(self.repeat)

    @property
    def n_slots(self) -> int:
        return int(self.repeat)

    def decode(self, local_index: int) -> Tuple[str, ...]:
        """Mixed-radix decode of this axis's own index into slot labels."""
        if not 0 <= local_index < self.size:
            raise IndexError(
                f"index {local_index} outside axis {self.name!r} of size {self.size}"
            )
        out: List[str] = []
        rem = int(local_index)
        for _ in range(self.n_slots):
            rem, digit = divmod(rem, self.radix)
            out.append(self.states[digit])
        return tuple(reversed(out))

    def encode(self, labels: Sequence[str]) -> int:
        if len(labels) != self.n_slots:
            raise ValueError(
                f"axis {self.name!r} takes {self.n_slots} labels, got {len(labels)}"
            )
        idx = 0
        for lab in labels:
            try:
                digit = self.states.index(lab)
            except ValueError:
                raise ValueError(f"{lab!r} is not a state of axis {self.name!r}") from None
            idx = idx * self.radix + digit
        return idx


def residue_axis(positions: Sequence[int] = SLUGCAS9_LIBRARY_POSITIONS) -> Axis:
    """Protein-level library: 20 amino acids at each named position."""
    return Axis(
        name="residue",
        states=tuple(AA20),
        repeat=len(positions),
        description=f"amino acid at residues {','.join(str(p) for p in positions)}",
    )


def nnk_codon_axis(n_positions: int = len(SLUGCAS9_LIBRARY_POSITIONS)) -> Axis:
    """DNA-level library: 32 NNK codons at each position."""
    return Axis(
        name="nnk_codon",
        states=NNK_CODONS,
        repeat=int(n_positions),
        description="NNK codon per variable position (32 codons, one of them TAG stop)",
    )


def extended_state_axis(n_positions: int = 33) -> Axis:
    """33 states per position: the 32 NNK codons plus the unmutated wild type.

    With n_positions = 33 this axis alone has 33^33 cells, which is the largest
    space this module is designed to address.
    """
    return Axis(
        name="extended_state",
        states=NNK_CODONS + (WILDTYPE_STATE,),
        repeat=int(n_positions),
        description="32 NNK codons plus the unmutated wild-type state, per position",
    )


def pam_family_axis(families: Sequence[str] = ("NNAA", "NNAT", "NNAC", "NNAG")) -> Axis:
    return Axis(
        name="pam_family",
        states=tuple(families),
        repeat=1,
        description="PAM family the variant is scored against",
    )


def protospacer_axis(length: int = 20) -> Axis:
    return Axis(
        name="protospacer",
        states=tuple(ALPHABET),
        repeat=int(length),
        description=f"{length}-nt protospacer, 4^{length} possibilities",
    )


class CombinatorialSpace:
    """A product of axes, addressed by exact integer index.

    Nothing is materialized. `size` is an exact Python int of whatever magnitude
    the axes imply; `address` decodes one index in O(total slots); `index_of`
    encodes back. Equality of round trip is tested, not assumed.
    """

    def __init__(self, axes: Sequence[Axis], name: str = "") -> None:
        if not axes:
            raise ValueError("a space needs at least one axis")
        names = [a.name for a in axes]
        if len(set(names)) != len(names):
            raise ValueError(f"duplicate axis names: {names}")
        self.axes: Tuple[Axis, ...] = tuple(axes)
        self.name = name or " x ".join(names)

    # -- cardinality -------------------------------------------------------- #

    @property
    def size(self) -> int:
        total = 1
        for a in self.axes:
            total *= a.size
        return total

    @property
    def n_slots(self) -> int:
        """Total independent slots across all axes: the Hamming dimension."""
        return sum(a.n_slots for a in self.axes)

    def __len__(self) -> int:
        """Deliberately refuses when the size exceeds the platform int.

        len() must return a machine int, so for a space like 33^33 it would lie
        or raise obscurely. Use `.size`.
        """
        s = self.size
        if s > 2 ** 63 - 1:
            raise OverflowError(
                f"space {self.name!r} has {s} cells, too many for len(); use .size"
            )
        return s

    def describe(self) -> Dict[str, object]:
        return {
            "name": self.name,
            "size": self.size,
            "size_sci": f"{self.size:.4E}" if self.size > 10 ** 6 else str(self.size),
            "n_axes": len(self.axes),
            "n_slots": self.n_slots,
            "axes": [
                {"name": a.name, "radix": a.radix, "slots": a.n_slots,
                 "size": a.size, "description": a.description}
                for a in self.axes
            ],
            "notice": SIMULATION_NOTICE,
        }

    # -- addressing --------------------------------------------------------- #

    def address(self, index: int) -> Dict[str, Tuple[str, ...]]:
        """Decode an integer index into one concrete cell."""
        index = int(index)
        if not 0 <= index < self.size:
            raise IndexError(f"index {index} outside space {self.name!r} of size {self.size}")
        out: Dict[str, Tuple[str, ...]] = {}
        rem = index
        for a in reversed(self.axes):
            rem, local = divmod(rem, a.size)
            out[a.name] = a.decode(local)
        return {a.name: out[a.name] for a in self.axes}

    def index_of(self, cell: Dict[str, Sequence[str]]) -> int:
        """Encode a cell back to its index. Inverse of `address`."""
        missing = [a.name for a in self.axes if a.name not in cell]
        if missing:
            raise ValueError(f"cell is missing axes {missing}")
        idx = 0
        for a in self.axes:
            idx = idx * a.size + a.encode(tuple(cell[a.name]))
        return idx

    def flatten(self, index: int, sep: str = "|") -> str:
        """A short printable key for a cell, stable across runs."""
        cell = self.address(index)
        return sep.join("".join(cell[a.name]) for a in self.axes)

    # -- sampling ----------------------------------------------------------- #

    def random_indices(self, n: int, seed: int = 0) -> List[int]:
        """Uniform indices over the whole space, however large.

        numpy's integer generators top out at 64 bits, so this draws from a
        deterministic hash stream instead and reduces modulo the exact size.
        For sizes far below 2^256 the modulo bias is negligible.
        """
        if int(n) < 0:
            raise ValueError("n cannot be negative")
        size = self.size
        out: List[int] = []
        for i in range(int(n)):
            h = hashlib.sha256(f"{self.name}|{seed}|{i}".encode()).digest()
            out.append(int.from_bytes(h, "big") % size)
        return out

    def stride(self, start: int, step: int, count: int) -> List[int]:
        """A deterministic arithmetic walk, wrapped into range."""
        if int(step) == 0:
            raise ValueError("step cannot be zero")
        size = self.size
        return [(int(start) + i * int(step)) % size for i in range(int(count))]

    # -- locality ----------------------------------------------------------- #

    def hamming_ball_size(self, radius: int) -> int:
        """Exact number of cells within `radius` slot changes of any one cell.

        Slots differ in radix across axes, so this is a product over the
        multiset of radices rather than a single binomial. Computed by
        convolution of per-slot generating polynomials, which stays exact.
        """
        radius = int(radius)
        if radius < 0:
            raise ValueError("radius cannot be negative")
        radii: List[int] = []
        for a in self.axes:
            radii.extend([a.radix] * a.n_slots)
        # coefficient k of the product of (1 + (r_i - 1) x) over slots
        poly = [1]
        for r in radii:
            nxt = [0] * (len(poly) + 1)
            for k, c in enumerate(poly):
                nxt[k] += c
                nxt[k + 1] += c * (r - 1)
            poly = nxt
        return sum(poly[: radius + 1])

    def neighbours(self, index: int, radius: int = 1, limit: int = 10_000) -> Iterator[int]:
        """Indices within `radius` slot changes, up to `limit`.

        Bounded on purpose. A radius-3 ball in 33^33 holds 1.79e8 cells, which
        is scannable but not returnable as a list, so callers take what they
        need and stop.
        """
        radius, limit = int(radius), int(limit)
        if radius < 1:
            raise ValueError("radius must be at least 1")
        base = self.address(index)
        slots: List[Tuple[str, int]] = []
        for a in self.axes:
            slots.extend((a.name, i) for i in range(a.n_slots))

        yielded = 0
        for r in range(1, radius + 1):
            for combo in itertools.combinations(range(len(slots)), r):
                alternatives = []
                for s in combo:
                    axis_name, slot_i = slots[s]
                    axis = next(a for a in self.axes if a.name == axis_name)
                    current = base[axis_name][slot_i]
                    alternatives.append(
                        [(axis_name, slot_i, st) for st in axis.states if st != current]
                    )
                for choice in itertools.product(*alternatives):
                    cell = {k: list(v) for k, v in base.items()}
                    for axis_name, slot_i, st in choice:
                        cell[axis_name][slot_i] = st
                    yield self.index_of(cell)
                    yielded += 1
                    if yielded >= limit:
                        return

    # -- honesty ------------------------------------------------------------ #

    def coverage(self, n_scored: int) -> Dict[str, object]:
        """What fraction of the space `n_scored` cells actually represents."""
        size = self.size
        n = int(n_scored)
        # exact rational, rendered without float overflow
        fraction = n / size if size < 10 ** 300 else 0.0
        return {
            "space": self.name,
            "size": size,
            "scored": n,
            "fraction": fraction,
            "fraction_sci": f"{fraction:.3E}",
            "one_in": (size // n) if n else None,
            "enumerable": size <= 10 ** 9,
            "verdict": (
                "complete" if n >= size
                else "representative sample" if size and n / max(size, 1) > 1e-3
                else "a vanishing fraction; treat results as local, not global"
            ),
        }


# --------------------------------------------------------------------------- #
# Named spaces
# --------------------------------------------------------------------------- #

def library_space(level: str = "protein", with_pam: bool = True) -> CombinatorialSpace:
    """The paper's own 5-position library, at protein or DNA level."""
    if level == "protein":
        axes = [residue_axis()]
    elif level == "dna":
        axes = [nnk_codon_axis()]
    else:
        raise ValueError("level must be 'protein' or 'dna'")
    if with_pam:
        axes.append(pam_family_axis())
    return CombinatorialSpace(axes, name=f"5NNK-{level}" + ("-x-PAM" if with_pam else ""))


def extended_library_space(positions: int = 33, with_pam: bool = False) -> CombinatorialSpace:
    """The extended library: `positions` slots, 33 states each.

    At positions = 33 this is 33^33 = 1.29e50 cells. Addressable, not
    enumerable; see CombinatorialSpace.coverage.
    """
    axes = [extended_state_axis(positions)]
    if with_pam:
        axes.append(pam_family_axis())
    return CombinatorialSpace(axes, name=f"extended-{positions}pos-33state"
                                        + ("-x-PAM" if with_pam else ""))


def variant_pam_protospacer_space(
    level: str = "protein", protospacer_len: int = 20,
) -> CombinatorialSpace:
    """Variant x PAM family x protospacer: about 1.4e19 at protein level."""
    base = residue_axis() if level == "protein" else nnk_codon_axis()
    return CombinatorialSpace(
        [base, pam_family_axis(), protospacer_axis(protospacer_len)],
        name=f"5NNK-{level}-x-PAM-x-protospacer{protospacer_len}",
    )


# --------------------------------------------------------------------------- #
# Coverage ledger
# --------------------------------------------------------------------------- #

class CoverageLedger:
    """Records which cells of which spaces have actually been scored.

    Exists so that nobody reads a space's cardinality as a dataset size. The
    ledger stores index sets per space, deduplicated, and reports the true
    fraction touched.
    """

    def __init__(self) -> None:
        self._spaces: Dict[str, CombinatorialSpace] = {}
        self._seen: Dict[str, set] = {}

    def record(self, space: CombinatorialSpace, indices: Iterable[int]) -> "CoverageLedger":
        self._spaces.setdefault(space.name, space)
        bucket = self._seen.setdefault(space.name, set())
        size = space.size
        for i in indices:
            i = int(i)
            if not 0 <= i < size:
                raise IndexError(f"index {i} outside space {space.name!r}")
            bucket.add(i)
        return self

    def report(self) -> Dict[str, object]:
        out: Dict[str, object] = {}
        for name, space in self._spaces.items():
            out[name] = space.coverage(len(self._seen.get(name, ())))
        out["notice"] = SIMULATION_NOTICE
        return out

    def scored(self, space_name: str) -> int:
        return len(self._seen.get(space_name, ()))


# --------------------------------------------------------------------------- #
# Lexicon -- the dictionary layer
# --------------------------------------------------------------------------- #

@dataclass(frozen=True)
class Term:
    """One controlled term: what it means, what else it is called, who says so."""

    term: str
    kind: str
    definition: str
    synonyms: Tuple[str, ...] = ()
    source: str = ""


class Lexicon:
    """A dictionary of controlled terms with synonym resolution.

    Exists so that a query naming "Cpf1" or "SpyCas9" resolves to the same entry
    as "AsCas12a" or "SpCas9", and so that a term the engine does not know is
    reported as unknown rather than guessed at.
    """

    def __init__(self, terms: Iterable[Term] = ()) -> None:
        self._terms: Dict[str, Term] = {}
        self._synonyms: Dict[str, str] = {}
        for t in terms:
            self.add(t)

    def add(self, term: Term) -> "Lexicon":
        key = term.term.lower()
        if key in self._terms:
            raise ValueError(f"term {term.term!r} is already defined")
        self._terms[key] = term
        for s in term.synonyms:
            sk = s.lower()
            existing = self._synonyms.get(sk)
            if existing and existing != key:
                raise ValueError(
                    f"synonym {s!r} already points at {existing!r}, cannot also mean {key!r}"
                )
            self._synonyms[sk] = key
        return self

    def resolve(self, name: str) -> Optional[Term]:
        key = name.lower()
        if key in self._terms:
            return self._terms[key]
        canonical = self._synonyms.get(key)
        return self._terms.get(canonical) if canonical else None

    def define(self, name: str) -> str:
        t = self.resolve(name)
        if t is None:
            known = ", ".join(sorted(self._terms)[:8])
            return f"unknown term {name!r}; the lexicon holds {len(self._terms)} terms including {known}"
        syn = f" (also {', '.join(t.synonyms)})" if t.synonyms else ""
        src = f" [{t.source}]" if t.source else ""
        return f"{t.term}{syn}: {t.definition}{src}"

    def by_kind(self, kind: str) -> List[Term]:
        return sorted((t for t in self._terms.values() if t.kind == kind),
                      key=lambda t: t.term)

    def kinds(self) -> List[str]:
        return sorted({t.kind for t in self._terms.values()})

    def __len__(self) -> int:
        return len(self._terms)

    def __contains__(self, name: object) -> bool:
        return isinstance(name, str) and self.resolve(name) is not None


# --------------------------------------------------------------------------- #
# Almanac -- transcribed constants with their sources
# --------------------------------------------------------------------------- #

@dataclass(frozen=True)
class Constant:
    """A number taken from a paper, with the paper named.

    `kind` separates a reported measurement from a structural fact from an
    engine default, because they carry very different authority.
    """

    key: str
    value: object
    units: str
    kind: str            # "reported", "structural", "engine_default", "derived"
    source: str
    note: str = ""


class Almanac:
    """Every constant the engine took from the literature, in one place.

    The point is auditability: any number in the engine's behaviour can be
    traced to a paper or marked as the engine's own choice. Nothing here is
    computed at import time from another entry, so no entry can drift.
    """

    def __init__(self, constants: Iterable[Constant] = ()) -> None:
        self._c: Dict[str, Constant] = {}
        for c in constants:
            self.add(c)

    def add(self, c: Constant) -> "Almanac":
        if c.kind not in ("reported", "structural", "engine_default", "derived"):
            raise ValueError(f"unknown constant kind {c.kind!r}")
        if c.key in self._c:
            raise ValueError(f"constant {c.key!r} already recorded")
        self._c[c.key] = c
        return self

    def get(self, key: str) -> Constant:
        if key not in self._c:
            raise KeyError(f"no constant {key!r}; have {len(self._c)} entries")
        return self._c[key]

    def value(self, key: str) -> object:
        return self.get(key).value

    def cite(self, key: str) -> str:
        c = self.get(key)
        unit = f" {c.units}" if c.units else ""
        return f"{c.key} = {c.value}{unit} ({c.kind}, {c.source})"

    def by_kind(self, kind: str) -> List[Constant]:
        return sorted((c for c in self._c.values() if c.kind == kind), key=lambda c: c.key)

    def by_source(self, source_fragment: str) -> List[Constant]:
        f = source_fragment.lower()
        return sorted((c for c in self._c.values() if f in c.source.lower()),
                      key=lambda c: c.key)

    def keys(self) -> List[str]:
        return sorted(self._c)

    def __len__(self) -> int:
        return len(self._c)


# --------------------------------------------------------------------------- #
# Catalog -- the library layer
# --------------------------------------------------------------------------- #

@dataclass(frozen=True)
class Work:
    """A catalogued source and what the engine actually took from it.

    `taken` is the honest field: it names what was used, so a reader can tell a
    paper that shaped the code from one that was merely read.
    """

    key: str
    authors: str
    year: int
    venue: str
    doi: str
    subject_terms: Tuple[str, ...]
    taken: Tuple[str, ...]
    peer_reviewed: bool = True
    note: str = ""


class Catalog:
    """A card catalog with a term-to-work cross-reference index."""

    def __init__(self, works: Iterable[Work] = ()) -> None:
        self._works: Dict[str, Work] = {}
        self._index: Dict[str, List[str]] = {}
        for w in works:
            self.add(w)

    def add(self, work: Work) -> "Catalog":
        if work.key in self._works:
            raise ValueError(f"work {work.key!r} is already catalogued")
        self._works[work.key] = work
        for term in work.subject_terms:
            self._index.setdefault(term.lower(), []).append(work.key)
        return self

    def get(self, key: str) -> Work:
        if key not in self._works:
            raise KeyError(f"no work {key!r}; have {sorted(self._works)}")
        return self._works[key]

    def cross_reference(self, term: str) -> List[Work]:
        """Every catalogued work filed under a subject term."""
        return [self._works[k] for k in self._index.get(term.lower(), [])]

    def subject_terms(self) -> List[str]:
        return sorted(self._index)

    def keys(self) -> List[str]:
        return sorted(self._works)

    def citation(self, key: str) -> str:
        w = self.get(key)
        return f"{w.authors} ({w.year}) {w.venue}. doi:{w.doi}"

    def provenance_of(self, contribution_fragment: str) -> List[Tuple[str, str]]:
        """Which work contributed a given thing, searched over `taken`."""
        f = contribution_fragment.lower()
        hits = []
        for k, w in sorted(self._works.items()):
            for t in w.taken:
                if f in t.lower():
                    hits.append((k, t))
        return hits

    def __len__(self) -> int:
        return len(self._works)


# --------------------------------------------------------------------------- #
# Circumference -- the declared search scope
# --------------------------------------------------------------------------- #

@dataclass(frozen=True)
class Verdict:
    """The answer to "is this inside the circumference?"."""

    inside: bool
    kind: str
    value: str
    reason: str

    def __bool__(self) -> bool:
        return self.inside


class Circumference:
    """The scope the source papers delimit, declared rather than assumed.

    A query naming an entity outside the declared scope gets a Verdict saying so
    and why. That is the difference between a reference work and a search engine:
    a reference work knows the edge of its own coverage.
    """

    def __init__(
        self,
        name: str,
        inside: Dict[str, Sequence[str]],
        excluded: Dict[str, str],
        sources: Sequence[str] = (),
        kind_sources: Optional[Dict[str, str]] = None,
    ) -> None:
        self.name = name
        self._inside = {k: tuple(v) for k, v in inside.items()}
        self._excluded = dict(excluded)
        self.sources = tuple(sources)
        # Where each boundary came from. Not every kind is delimited by the
        # papers: some are the engine's own curation, and a reference work
        # should say which is which rather than let them blur.
        self._kind_sources = dict(kind_sources or {})
        unknown = set(self._kind_sources) - set(self._inside)
        if unknown:
            raise ValueError(f"kind_sources names kinds not in scope: {sorted(unknown)}")

    def kinds(self) -> List[str]:
        return sorted(self._inside)

    def members(self, kind: str) -> Tuple[str, ...]:
        if kind not in self._inside:
            raise KeyError(f"no kind {kind!r}; have {self.kinds()}")
        return self._inside[kind]

    def check(self, kind: str, value: str) -> Verdict:
        if kind in self._excluded:
            return Verdict(False, kind, value,
                           f"{kind} is outside this circumference: {self._excluded[kind]}")
        if kind not in self._inside:
            return Verdict(False, kind, value,
                           f"unknown kind {kind!r}; the circumference covers {self.kinds()}")
        allowed = self._inside[kind]
        if value in allowed:
            return Verdict(True, kind, value, f"{value} is a declared {kind}")
        lowered = {a.lower(): a for a in allowed}
        if value.lower() in lowered:
            return Verdict(True, kind, value,
                           f"{value} matches declared {kind} {lowered[value.lower()]}")
        return Verdict(False, kind, value,
                       f"{value} is not among the {len(allowed)} declared {kind} values")

    def excluded_kinds(self) -> Dict[str, str]:
        return dict(self._excluded)

    def kind_source(self, kind: str) -> str:
        """Where this kind's membership list came from."""
        if kind not in self._inside:
            raise KeyError(f"no kind {kind!r}; have {self.kinds()}")
        return self._kind_sources.get(kind, "undeclared")

    def undeclared_kinds(self) -> List[str]:
        """Kinds whose provenance was never stated. Should be empty."""
        return sorted(set(self._inside) - set(self._kind_sources))

    def describe(self) -> Dict[str, object]:
        return {
            "name": self.name,
            "kinds": {k: list(v) for k, v in self._inside.items()},
            "counts": {k: len(v) for k, v in self._inside.items()},
            "excluded": dict(self._excluded),
            "kind_sources": dict(self._kind_sources),
            "undeclared_kinds": self.undeclared_kinds(),
            "sources": list(self.sources),
            "notice": SIMULATION_NOTICE,
        }


# --------------------------------------------------------------------------- #
# Populated instances
# --------------------------------------------------------------------------- #

_CHENG = "cheng2026:s41467-026-79035-1"
_ZHENG = "zheng2024:s41392-024-01750-2"
_KIM = "kim2025:s12276-025-01462-9"
_YIN = "yin2026:s41467-026-79722-z"
_ORVIETO = "orvieto2023:arXiv-2303.06349"

ATLAS_LEXICON = Lexicon([
    # nucleases
    Term("SpCas9", "nuclease", "Streptococcus pyogenes Cas9; NGG PAM, 20-nt spacer",
         ("SpyCas9", "Cas9"), _ZHENG),
    Term("SpCas9-VQR", "nuclease", "PAM-relaxed SpCas9 variant recognising NGA", (), _ZHENG),
    Term("SaCas9", "nuclease", "Staphylococcus aureus Cas9; NNGRRT PAM, compact", (), _ZHENG),
    Term("SlugCas9", "nuclease",
         "Staphylococcus lugdunensis Cas9; compact scaffold, NNGG PAM in wild type",
         ("Staphylococcus lugdunensis Cas9",), _CHENG),
    Term("AsCas12a", "nuclease",
         "Acidaminococcus Cas12a; 5' TTTV PAM, staggered cut, crRNA-guided",
         ("AsCpf1", "Cpf1", "Cas12a"), _ZHENG),
    Term("SCas9", "nuclease",
         "split RNA-guided Cas9: sgRNA partitioned into independent scaffold and "
         "spacer modules, giving trans-cleavage without cis-cleavage",
         ("split Cas9", "split RNA-guided Cas9"), _YIN),
    # PAM
    Term("PAM", "concept",
         "protospacer adjacent motif; the short sequence a nuclease requires beside "
         "its target, which bounds where it can be aimed",
         ("protospacer adjacent motif",), _ZHENG),
    Term("NNAN", "pam_family",
         "the PAM family comprising NNAA, NNAT, NNAC and NNAG; difficult to access "
         "even for PAM-relaxed Cas9 variants", (), _CHENG),
    Term("protospacer", "concept",
         "the target sequence a guide matches; position 1 is its first nucleotide, "
         "with the PAM at 21-23 for a 20-nt SpCas9 spacer", (), _ZHENG),
    Term("seed region", "concept",
         "the PAM-proximal span of a guide where a mismatch costs most activity",
         ("seed",), _KIM),
    # editors
    Term("CBE", "editor", "cytosine base editor; installs C-G to T-A",
         ("cytosine base editor",), _ZHENG),
    Term("ABE", "editor", "adenine base editor; installs A-T to G-C",
         ("adenine base editor",), _ZHENG),
    Term("CGBE", "editor", "C-G to G-C transversion base editor", (), _ZHENG),
    Term("base editing activity window", "concept",
         "protospacer positions 4-8 for typical Cas9-based CBEs and ABEs, where the "
         "deaminase can reach substrate in the R-loop",
         ("editing window", "activity window"), _ZHENG),
    Term("prime editor", "editor",
         "Cas9 nickase fused to a reverse transcriptase, directed by a pegRNA "
         "carrying spacer, primer binding site and RT template",
         ("PE", "pegRNA editor"), _ZHENG),
    # methods
    Term("Sequence Display", "method",
         "couples each protein variant in a library to a recording barcode edited by "
         "a base editor, so sequencing variant and barcode together reads out activity",
         (), _CHENG),
    Term("pLM", "method",
         "protein language model; here ESM-2 and SaProt at 35M parameters, coupled to "
         "an MLP head to learn a sequence-activity landscape",
         ("protein language model",), _CHENG),
    Term("LRU", "method",
         "Linear Recurrent Unit: a stable diagonal complex linear recurrence with "
         "exponential parameterization, ring initialization and forward-pass "
         "normalization",
         ("linear recurrent unit",), _ORVIETO),
    Term("NNK", "concept",
         "a degenerate codon, any base, any base, then G or T: 32 codons covering all "
         "20 amino acids with one stop codon, TAG", (), _CHENG),
    # metrics
    Term("Spearman", "metric", "rank correlation; insensitive to monotone rescaling",
         ("spearman correlation",), _CHENG),
    Term("P@K", "metric", "precision at K: share of the predicted top K that is truly top K",
         ("precision at k",), _CHENG),
    Term("NDCG@K", "metric",
         "normalized discounted cumulative gain at K; rewards ranking high-activity "
         "cells early", ("ndcg",), _CHENG),
    Term("LoD", "metric", "limit of detection; the lowest analyte concentration an assay resolves",
         ("limit of detection",), _YIN),
    # off-target
    Term("CFD", "metric",
         "cutting frequency determination score for off-target activity; requires a "
         "published per-position mismatch matrix that this engine does not bundle",
         ("cutting frequency determination",), _KIM),
    Term("trans-cleavage", "concept",
         "cleavage of bystander nucleic acid after target recognition, which is what "
         "makes a nuclease usable as a detector", (), _YIN),
])


ATLAS_ALMANAC = Almanac([
    Constant("slugcas9.library_positions", SLUGCAS9_LIBRARY_POSITIONS, "residue number",
             "reported", _CHENG, "the five variable residues of the 5NNK library"),
    Constant("slugcas9.variants_scored", 114_277, "variants", "reported", _CHENG,
             "variants scored across the NNAN PAM landscape"),
    Constant("slugcas9.pam_families", ("NNAA", "NNAT", "NNAC", "NNAG"), "", "reported",
             _CHENG, "the four NNAN families resolved in parallel"),
    Constant("plm.models", ("ESM-2 (35M)", "SaProt (35M)"), "", "reported", _CHENG,
             "base protein language models, SaProt modestly ahead of ESM-2"),
    Constant("plm.ensemble_members", 5, "models", "reported", _CHENG,
             "trained models per ensemble, built separately for each base model"),
    Constant("base_edit.window", BASE_EDIT_WINDOW, "protospacer position", "reported",
             _ZHENG, "activity window for typical Cas9-based CBEs and ABEs"),
    Constant("base_edit.pam_positions", (21, 23), "protospacer position", "reported",
             _ZHENG, "where the PAM sits when position 1 is the first protospacer base"),
    Constant("prime_edit.pe2_gain_over_pe1", 3.0, "fold", "reported", _ZHENG,
             "a ratio, not an efficiency; no absolute value is derived from it"),
    Constant("detection.ssdna_lod", 1.0e-11, "M", "reported", _YIN,
             "direct ssDNA detection, reported as approximately 10 pM"),
    Constant("detection.mir21_direct_lod", 2.2e-12, "M", "reported", _YIN,
             "direct miR-21 detection"),
    Constant("detection.dsdna_rpa_lod", 1.0e-18, "M", "reported", _YIN,
             "dsDNA with recombinase polymerase amplification, PAM-independent"),
    Constant("detection.sars2_rtrpa_lod", 1.0e-17, "M", "reported", _YIN,
             "SARS-CoV-2 RNA with RT-RPA and lateral-flow readout"),
    Constant("detection.mir21_autocatalytic_lod", 1.0e-19, "M", "reported", _YIN,
             "toehold-regulated autocatalytic circuit, no conventional amplification"),
    Constant("lru.r_min", 0.4, "", "reported", _ORVIETO, "ring initialization inner radius"),
    Constant("lru.r_max", 0.9, "", "reported", _ORVIETO, "ring initialization outer radius"),
    Constant("nnk.codons", 32, "codons", "structural", _CHENG,
             "4 x 4 x 2; one of them, TAG, is a stop"),
    Constant("nnk.stop_codons", 1, "codons", "structural", _CHENG, "TAG"),
    Constant("space.5nnk_protein", 20 ** 5, "cells", "derived", "engine",
             "20 amino acids at each of 5 positions"),
    Constant("space.5nnk_dna", 32 ** 5, "cells", "derived", "engine",
             "32 NNK codons at each of 5 positions"),
    Constant("space.protospacer_20nt", 4 ** 20, "cells", "derived", "engine",
             "every 20-nt protospacer"),
    Constant("space.extended_33x33", 33 ** 33, "cells", "derived", "engine",
             "33 positions, 33 states each: 32 NNK codons plus wild type"),
    Constant("kernel.default_state_dim", 256, "", "engine_default", "engine",
             "LRU state dimension chosen from a held-out sweep"),
    Constant("kernel.default_alpha", 1.0, "", "engine_default", "engine",
             "ridge strength; 10.0 scored marginally better at state_dim 256"),
])


ATLAS_CATALOG = Catalog([
    Work(_CHENG, "Cheng, Zheng, Ding et al.", 2026, "Nature Communications",
         "10.1038/s41467-026-79035-1",
         ("sequence display", "slugcas9", "nnan pam", "protein language model",
          "directed evolution", "pam engineering"),
         ("5NNK library positions 984/985/990/1012/1016",
          "the four NNAN PAM families",
          "nine named variants and their reported PAM preferences",
          "Spearman / Pearson / P@K / NDCG@K metric quartet",
          "five-model ensembling")),
    Work(_ZHENG, "Zheng, Li, Zhou et al.", 2024, "Signal Transduction and Targeted Therapy",
         "10.1038/s41392-024-01750-2",
         ("genome editing", "base editing", "prime editing", "pam", "delivery",
          "editing window"),
         ("base-editing activity window, protospacer positions 4-8",
          "PAM at protospacer positions 21-23",
          "SpCas9 NGG, SaCas9 NNGRRT, AsCas12a TTTV",
          "CBE / ABE / CGBE editor classes",
          "PE1 / PE2 / PE3 architectures")),
    Work(_KIM, "Kim, Go, Kang et al.", 2025, "Experimental & Molecular Medicine",
         "10.1038/s12276-025-01462-9",
         ("artificial intelligence", "guide rna design", "off-target prediction",
          "machine learning", "deep learning"),
         ("the model families used for guide efficiency and off-target prediction",
          "that CFD needs a published mismatch matrix, which is not bundled here",
          "the rationale for a recurrent core with a swappable readout")),
    Work(_YIN, "Yin, Xu, Xia et al.", 2026, "Nature Communications",
         "10.1038/s41467-026-79722-z",
         ("nucleic acid detection", "split sgrna", "trans-cleavage",
          "pam-independent", "point of care", "limit of detection"),
         ("six reported limits of detection, 10 pM down to 0.1 aM",
          "the scaffold / spacer module split",
          "that lambda exonuclease makes dsDNA detection PAM-independent"),
         note="Read in full; only the limits of detection and assay structure were "
              "encoded. Reagent concentrations were deliberately not taken."),
    Work(_ORVIETO, "Orvieto, Smith, Gu et al.", 2023, "arXiv preprint",
         "10.48550/arXiv.2303.06349",
         ("sequence model", "linear recurrent unit", "state space model",
          "long range arena", "recurrent neural network"),
         ("the LRU: diagonal complex recurrence",
          "exponential parameterization for structural stability",
          "ring initialization with r_min 0.4 and r_max 0.9",
          "gamma normalization of the forward pass"),
         peer_reviewed=False,
         note="Preprint, not peer reviewed; catalogued as such."),
])


PAPER_CIRCUMFERENCE = Circumference(
    name="enigma-biokernel-circumference-v1",
    inside={
        "nuclease": (
            "SpCas9", "SpCas9-VQR", "SaCas9", "AsCas12a", "SCas9",
            "SlugCas9-WT", "SlugCas9-SWEAR", "SlugCas9-GWQRR", "SlugCas9-VGRTR",
            "SlugCas9-GRRCR", "SlugCas9-ADRRK", "SlugCas9-SDRTR", "SlugCas9-SQRTR",
            "SlugCas9-ADRTR", "SlugCas9-NWMKW", "SlugCas9-NGQRR",
        ),
        "pam_family": PAM_FAMILIES,
        "editor_class": ("CBE", "ABE", "CGBE"),
        "prime_editor": ("PE1", "PE2", "PE3"),
        "analyte_class": ("ssDNA", "dsDNA", "RNA", "miRNA"),
        "assay_readout": ("fluorescence", "lateral_flow"),
        "amplification": ("none", "RPA", "RT-RPA", "autocatalytic"),
        "organism_sequence_source": ("homo_sapiens",),
        "assembly": ("GRCh38",),
        "model_family": ("CNN", "RNN", "LSTM", "BiLSTM", "XGBoost", "pLM-MLP", "LRU"),
        "metric": ("spearman", "pearson", "p_at_k", "ndcg_at_k", "lod"),
        "library_design": ("5NNK", "extended-33-state"),
        # The engine's own curated hallmark targets, retrieved as real GRCh38
        # sequence. These are not delimited by the five source papers, which is
        # recorded in kind_sources below.
        "gene_symbol": (
            "TERT", "CDKN2A", "TP53", "SIRT1", "FOXO3", "LMNA",
            "ATM", "MTOR", "KL", "IGF1R", "NFE2L2", "PRKAA1",
        ),
        # The subject terms ongoing literature ingestion may follow. These are
        # the catalog's own subject headings, so the frontier cannot drift wider
        # than the ground the five source papers already cover.
        "literature_subject": (
            "sequence display", "slugcas9", "nnan pam", "pam engineering",
            "protein language model", "directed evolution",
            "genome editing", "base editing", "prime editing", "editing window",
            "guide rna design", "off-target prediction",
            "nucleic acid detection", "split sgrna", "trans-cleavage",
            "pam-independent", "limit of detection",
            "sequence model", "linear recurrent unit", "state space model",
        ),
    },
    excluded={
        "wet_lab_protocol": "protocols, reagents and doses are out of scope by "
                            "engine policy, not by absence from the papers",
        "clinical_dosing": "no dose, schedule or administration route is in scope",
        "delivery_vehicle": "AAV, LNP and viral delivery are discussed in the "
                            "reviews but nothing about them is encoded here",
        "patient_data": "no identifiable or clinical record is ever in scope",
        "non_human_genome": "only GRCh38 human sequence was retrieved; other "
                            "organisms are reachable but not declared",
    },
    sources=(_CHENG, _ZHENG, _KIM, _YIN, _ORVIETO),
    kind_sources={
        "nuclease": f"{_CHENG}, {_ZHENG}, {_YIN}",
        "pam_family": f"{_CHENG}, {_ZHENG}",
        "editor_class": _ZHENG,
        "prime_editor": _ZHENG,
        "analyte_class": _YIN,
        "assay_readout": _YIN,
        "amplification": _YIN,
        "organism_sequence_source": "engine curation; only human sequence was retrieved",
        "assembly": "Ensembl GRCh38, as returned by the gene-lookup skill",
        "model_family": f"{_KIM}, {_ORVIETO}",
        "metric": f"{_CHENG}, {_YIN}",
        "library_design": f"{_CHENG}; the 33-state extension is the engine's own",
        "gene_symbol": "engine curation (hallmark targets), not from the source papers",
        "literature_subject": "the catalog's own subject headings, so the "
                              "frontier stays inside ground the papers cover",
    },
)
