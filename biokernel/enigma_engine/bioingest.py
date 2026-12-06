"""Resumable ingestion engine for the Enigma Engine bio kernel.

An ingestion engine that runs for months is mostly bookkeeping, not fetching.
What makes it survivable is that every run is bounded, every item is written
once, and the next run can tell exactly what the last one finished. So this
module is built around four properties, each of which is tested:

    append-only      the ledger is JSON Lines, opened in append mode, never
                     rewritten. A crash mid-run costs at most the item in flight
                     and leaves every earlier line intact.
    idempotent       an item is keyed by the SHA-256 of its canonical content,
                     so re-ingesting the same record is a no-op rather than a
                     duplicate. Re-running a finished batch changes nothing.
    resumable        state lives in the ledger, not in memory. A new engine over
                     the same ledger path reconstructs what has been seen and
                     continues; there is no separate state file to fall out of
                     step with the data.
    bounded          every run takes an item budget and a wall-clock budget and
                     stops at whichever binds first, then checkpoints. Nothing
                     here runs unbounded.

Scope is enforced, not assumed. Every request is checked against a
`Circumference` before an adapter is called, so the engine cannot quietly widen
from the subject matter the source papers delimit. A request outside it is
recorded as refused, with the reason, rather than silently dropped.

What this module does not do: schedule itself. "Ongoing" needs something outside
the process to call `run` again -- a scheduled task, a cron entry, a workflow
step. A session like this one sleeps shortly after it stops being used, so an
engine left running here would simply stop. Wire `run` to a scheduler and the
ledger does the rest.

Adapters are injected, never hard-wired, so the engine is testable without
network access and so a refused or unavailable source degrades one adapter
instead of the engine.
"""

from __future__ import annotations

import hashlib
import json
import os
import time
from dataclasses import dataclass, field, asdict
from typing import Callable, Dict, Iterable, List, Optional, Protocol, Sequence, Tuple

from .bioatlas import Circumference, PAPER_CIRCUMFERENCE
from .biokernel import SIMULATION_NOTICE

__all__ = [
    "IngestRequest",
    "IngestItem",
    "IngestResult",
    "Adapter",
    "CallableAdapter",
    "LocalFastaAdapter",
    "EnsemblCdsAdapter",
    "PrefetchedAdapter",
    "IngestionEngine",
    "content_hash",
]


# --------------------------------------------------------------------------- #
# Records
# --------------------------------------------------------------------------- #

def content_hash(payload: Dict[str, object]) -> str:
    """SHA-256 over a canonical JSON rendering of the payload.

    Keys are sorted and separators fixed, so two payloads that differ only in
    key order or whitespace hash the same. This is the dedup key; it must not
    depend on when or how the item was fetched, which is why fetch metadata is
    kept outside the hashed payload.
    """
    canonical = json.dumps(payload, sort_keys=True, separators=(",", ":"), default=str)
    return hashlib.sha256(canonical.encode("utf-8")).hexdigest()


@dataclass(frozen=True)
class IngestRequest:
    """One unit of work: what to fetch, from which adapter, under which kind."""

    adapter: str
    kind: str
    value: str
    params: Dict[str, object] = field(default_factory=dict)

    @property
    def key(self) -> str:
        return f"{self.adapter}|{self.kind}|{self.value}"


@dataclass
class IngestItem:
    """One ingested record, as written to the ledger."""

    content_sha256: str
    adapter: str
    source_id: str
    kind: str
    value: str
    payload: Dict[str, object]
    fetched_at: float
    run_id: str

    def to_json(self) -> str:
        return json.dumps({
            "type": "item",
            "content_sha256": self.content_sha256,
            "adapter": self.adapter,
            "source_id": self.source_id,
            "kind": self.kind,
            "value": self.value,
            "payload": self.payload,
            "fetched_at": self.fetched_at,
            "run_id": self.run_id,
        }, sort_keys=True, separators=(",", ":"), default=str)


@dataclass
class IngestResult:
    """What one bounded run did."""

    run_id: str
    requested: int = 0
    ingested: int = 0
    duplicates: int = 0
    refused: int = 0
    failed: int = 0
    remaining: int = 0
    seconds: float = 0.0
    stopped_because: str = "completed"
    refusals: List[Tuple[str, str]] = field(default_factory=list)
    failures: List[Tuple[str, str]] = field(default_factory=list)

    def as_dict(self) -> Dict[str, object]:
        d = asdict(self)
        d["notice"] = SIMULATION_NOTICE
        return d


# --------------------------------------------------------------------------- #
# Adapters
# --------------------------------------------------------------------------- #

class Adapter(Protocol):
    """A source of records.

    `fetch` returns zero or more payload dictionaries for one request, and may
    raise; the engine records the failure against the request rather than
    letting it end the run.
    """

    name: str
    source_id: str
    kinds: Tuple[str, ...]
    min_interval_s: float

    def fetch(self, request: IngestRequest) -> List[Dict[str, object]]: ...


@dataclass
class CallableAdapter:
    """Wraps a plain function as an adapter. Used for tests and for local data."""

    name: str
    source_id: str
    kinds: Tuple[str, ...]
    fn: Callable[[IngestRequest], List[Dict[str, object]]]
    min_interval_s: float = 0.0

    def fetch(self, request: IngestRequest) -> List[Dict[str, object]]:
        return list(self.fn(request))


@dataclass
class LocalFastaAdapter:
    """Reads sequence records out of a FASTA file already on disk.

    The engine's offline source: it lets ingestion be exercised, and a ledger
    rebuilt, with no network at all.
    """

    path: str
    name: str = "local_fasta"
    source_id: str = "local:fasta"
    kinds: Tuple[str, ...] = ("gene_symbol",)
    min_interval_s: float = 0.0

    def _records(self) -> Dict[str, Dict[str, object]]:
        if not os.path.exists(self.path):
            raise FileNotFoundError(f"no FASTA at {self.path}")
        out: Dict[str, Dict[str, object]] = {}
        header: Optional[str] = None
        chunks: List[str] = []

        def flush() -> None:
            if header is None:
                return
            fields = header.split("|")
            symbol = fields[0]
            seq = "".join(chunks)
            rec: Dict[str, object] = {"symbol": symbol, "sequence": seq,
                                      "length": len(seq), "header": header}
            for f in fields[1:]:
                if f.startswith("ENSG"):
                    rec["gene_id"] = f
                elif f.startswith("ENST"):
                    rec["transcript_id"] = f
                elif f.startswith("GRCh"):
                    rec["assembly"] = f
                elif f.startswith("source="):
                    rec["source"] = f.split("=", 1)[1]
            out[symbol.upper()] = rec

        with open(self.path, encoding="utf-8") as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    flush()
                    header, chunks = line[1:], []
                else:
                    chunks.append(line)
        flush()
        return out

    def fetch(self, request: IngestRequest) -> List[Dict[str, object]]:
        rec = self._records().get(request.value.upper())
        return [rec] if rec else []


@dataclass
class PrefetchedAdapter:
    """Serves records that something else already fetched.

    The ingestion engine owns the ledger, the dedup and the budgets; it does not
    have to own the fetching. An agent, a scheduled run or another process can
    gather records with whatever tools it has and hand them over here, and they
    are deduplicated and recorded on exactly the same terms as an adapter that
    fetched them itself.

    `records` maps a request value to its payloads. A value that is absent
    yields nothing, which the engine records as a satisfied request with zero
    items rather than a failure.
    """

    records: Dict[str, List[Dict[str, object]]]
    name: str = "prefetched"
    source_id: str = "prefetched:agent"
    kinds: Tuple[str, ...] = ("literature_subject", "gene_symbol")
    min_interval_s: float = 0.0

    def fetch(self, request: IngestRequest) -> List[Dict[str, object]]:
        return list(self.records.get(request.value, []))


@dataclass
class EnsemblCdsAdapter:
    """Fetches canonical CDS from Ensembl through the gene-lookup skill.

    The skill's own calls are used rather than a request written here, which is
    what keeps the engine inside the declared egress. `skill_dir` must hold the
    skill's `kernel.py`; when it does not, `fetch` raises and the engine records
    an ordinary failure, so a session without the skill degrades to the local
    adapter instead of breaking.
    """

    skill_dir: str
    name: str = "ensembl_cds"
    source_id: str = "ensembl:GRCh38"
    kinds: Tuple[str, ...] = ("gene_symbol",)
    min_interval_s: float = 0.4
    _ns: Optional[Dict[str, object]] = None

    def _calls(self) -> Dict[str, object]:
        if self._ns is None:
            kernel = os.path.join(self.skill_dir, "kernel.py")
            if not os.path.exists(kernel):
                raise FileNotFoundError(f"gene-lookup kernel not found at {kernel}")
            ns: Dict[str, object] = {}
            with open(kernel, encoding="utf-8") as fh:
                exec(fh.read(), ns)          # noqa: S102 - the skill's documented loader
            self._ns = ns
        return self._ns

    def fetch(self, request: IngestRequest) -> List[Dict[str, object]]:
        ns = self._calls()
        lookup = ns["ensembl_lookup"]
        sequence = ns["ensembl_sequence"]
        lk = lookup(request.value)
        if not lk.get("found"):
            return []
        rec = lk["record"]
        ct = rec.get("canonical_transcript")
        if not ct:
            return []
        tid = str(ct).split(".")[0]
        seq = sequence(stable_id=tid, seq_type="cds")
        if not seq.get("found"):
            return []
        return [{
            "symbol": rec.get("display_name"),
            "gene_id": rec.get("id"),
            "transcript_id": tid,
            "assembly": rec.get("assembly_name"),
            "chrom": rec.get("seq_region_name"),
            "start": rec.get("start"),
            "end": rec.get("end"),
            "strand": rec.get("strand"),
            "biotype": rec.get("biotype"),
            "sequence": str(seq["seq"]).upper(),
            "length": seq.get("length"),
            "source": "Ensembl",
        }]


# --------------------------------------------------------------------------- #
# Engine
# --------------------------------------------------------------------------- #

class IngestionEngine:
    """Bounded, resumable, circumference-checked ingestion over a JSONL ledger."""

    def __init__(
        self,
        ledger_path: str,
        circumference: Circumference = PAPER_CIRCUMFERENCE,
        enforce_circumference: bool = True,
    ) -> None:
        self.ledger_path = ledger_path
        self.circumference = circumference
        self.enforce_circumference = bool(enforce_circumference)
        self._adapters: Dict[str, Adapter] = {}
        self._queue: List[IngestRequest] = []
        self._last_call: Dict[str, float] = {}
        self._seen: set = set()
        self._done_requests: set = set()
        os.makedirs(os.path.dirname(os.path.abspath(ledger_path)) or ".", exist_ok=True)
        self._replay()

    # -- ledger ------------------------------------------------------------- #

    def _replay(self) -> None:
        """Rebuild state from the ledger. Tolerates a truncated final line.

        A crash can leave the last line half-written. That line is skipped and
        everything before it is kept, which is the whole reason the ledger is
        append-only rather than a rewritten file.
        """
        self._seen.clear()
        self._done_requests.clear()
        if not os.path.exists(self.ledger_path):
            return
        with open(self.ledger_path, encoding="utf-8") as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                try:
                    rec = json.loads(line)
                except json.JSONDecodeError:
                    continue      # truncated tail from an interrupted run
                if rec.get("type") == "item":
                    sha = rec.get("content_sha256")
                    if sha:
                        self._seen.add(sha)
                    self._done_requests.add(
                        f"{rec.get('adapter')}|{rec.get('kind')}|{rec.get('value')}"
                    )

    def _append(self, line: str) -> None:
        with open(self.ledger_path, "a", encoding="utf-8") as fh:
            fh.write(line + "\n")
            fh.flush()
            os.fsync(fh.fileno())

    # -- registration ------------------------------------------------------- #

    def register(self, adapter: Adapter) -> "IngestionEngine":
        if adapter.name in self._adapters:
            raise ValueError(f"adapter {adapter.name!r} is already registered")
        self._adapters[adapter.name] = adapter
        return self

    def adapters(self) -> List[str]:
        return sorted(self._adapters)

    # -- queue -------------------------------------------------------------- #

    def enqueue(self, requests: Iterable[IngestRequest], skip_done: bool = True) -> int:
        """Add work. Requests already satisfied in the ledger are skipped."""
        added = 0
        queued = {r.key for r in self._queue}
        for r in requests:
            if r.adapter not in self._adapters:
                raise KeyError(f"no adapter {r.adapter!r}; have {self.adapters()}")
            if r.key in queued:
                continue
            if skip_done and r.key in self._done_requests:
                continue
            self._queue.append(r)
            queued.add(r.key)
            added += 1
        return added

    def pending(self) -> int:
        return len(self._queue)

    # -- running ------------------------------------------------------------ #

    def run(
        self,
        max_items: int = 100,
        max_seconds: float = 60.0,
        run_id: Optional[str] = None,
        now: Callable[[], float] = time.monotonic,
        sleep: Callable[[float], None] = time.sleep,
    ) -> IngestResult:
        """Process the queue within both budgets, then checkpoint.

        `now` and `sleep` are injected so rate limiting and budgets can be
        tested without real waiting.
        """
        if int(max_items) < 0 or float(max_seconds) < 0:
            raise ValueError("budgets cannot be negative")
        rid = run_id or hashlib.sha256(f"{self.ledger_path}|{time.time()}".encode()
                                       ).hexdigest()[:12]
        started = now()
        res = IngestResult(run_id=rid)
        self._append(json.dumps({"type": "run_start", "run_id": rid,
                                 "at": time.time(), "queued": len(self._queue)},
                                sort_keys=True, separators=(",", ":")))

        while self._queue:
            if res.requested >= int(max_items):
                res.stopped_because = "item budget"
                break
            if now() - started >= float(max_seconds):
                res.stopped_because = "time budget"
                break

            request = self._queue.pop(0)
            res.requested += 1

            if self.enforce_circumference:
                verdict = self.circumference.check(request.kind, request.value)
                if not verdict.inside:
                    res.refused += 1
                    res.refusals.append((request.key, verdict.reason))
                    self._append(json.dumps(
                        {"type": "refused", "run_id": rid, "request": request.key,
                         "reason": verdict.reason, "at": time.time()},
                        sort_keys=True, separators=(",", ":")))
                    continue

            adapter = self._adapters[request.adapter]
            wait = adapter.min_interval_s - (now() - self._last_call.get(adapter.name, -1e9))
            if wait > 0:
                sleep(wait)
            self._last_call[adapter.name] = now()

            try:
                payloads = adapter.fetch(request)
            except Exception as exc:                     # one bad source, not a dead run
                res.failed += 1
                res.failures.append((request.key, f"{type(exc).__name__}: {exc}"))
                self._append(json.dumps(
                    {"type": "failed", "run_id": rid, "request": request.key,
                     "error": f"{type(exc).__name__}: {exc}", "at": time.time()},
                    sort_keys=True, separators=(",", ":")))
                continue

            for payload in payloads:
                sha = content_hash(payload)
                if sha in self._seen:
                    res.duplicates += 1
                    continue
                item = IngestItem(
                    content_sha256=sha, adapter=adapter.name, source_id=adapter.source_id,
                    kind=request.kind, value=request.value, payload=payload,
                    fetched_at=time.time(), run_id=rid,
                )
                self._append(item.to_json())
                self._seen.add(sha)
                res.ingested += 1
            self._done_requests.add(request.key)

        res.remaining = len(self._queue)
        res.seconds = round(now() - started, 4)
        self._append(json.dumps(
            {"type": "run_end", "run_id": rid, "at": time.time(),
             "ingested": res.ingested, "duplicates": res.duplicates,
             "refused": res.refused, "failed": res.failed,
             "remaining": res.remaining, "stopped_because": res.stopped_because},
            sort_keys=True, separators=(",", ":")))
        return res

    # -- reading back ------------------------------------------------------- #

    def items(self, kind: Optional[str] = None, adapter: Optional[str] = None
              ) -> List[Dict[str, object]]:
        out: List[Dict[str, object]] = []
        if not os.path.exists(self.ledger_path):
            return out
        with open(self.ledger_path, encoding="utf-8") as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                try:
                    rec = json.loads(line)
                except json.JSONDecodeError:
                    continue
                if rec.get("type") != "item":
                    continue
                if kind and rec.get("kind") != kind:
                    continue
                if adapter and rec.get("adapter") != adapter:
                    continue
                out.append(rec)
        return out

    def status(self) -> Dict[str, object]:
        runs: List[Dict[str, object]] = []
        counts = {"item": 0, "refused": 0, "failed": 0}
        if os.path.exists(self.ledger_path):
            with open(self.ledger_path, encoding="utf-8") as fh:
                for line in fh:
                    line = line.strip()
                    if not line:
                        continue
                    try:
                        rec = json.loads(line)
                    except json.JSONDecodeError:
                        continue
                    t = rec.get("type")
                    if t in counts:
                        counts[t] += 1
                    elif t == "run_end":
                        runs.append(rec)
        return {
            "ledger": self.ledger_path,
            "ledger_bytes": os.path.getsize(self.ledger_path)
            if os.path.exists(self.ledger_path) else 0,
            "unique_items": len(self._seen),
            "ledger_counts": counts,
            "completed_runs": len(runs),
            "last_run": runs[-1] if runs else None,
            "pending": self.pending(),
            "adapters": self.adapters(),
            "circumference": self.circumference.name,
            "enforcing_circumference": self.enforce_circumference,
            "notice": SIMULATION_NOTICE,
        }

    def sequences(self) -> Dict[str, str]:
        """Every ingested sequence, keyed by symbol. The off-target substrate."""
        out: Dict[str, str] = {}
        for rec in self.items(kind="gene_symbol"):
            payload = rec.get("payload") or {}
            sym, seq = payload.get("symbol"), payload.get("sequence")
            if sym and seq:
                out[str(sym)] = str(seq)
        return out
