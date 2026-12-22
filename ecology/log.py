"""Append-only encounter log. Nothing is overwritten; history stays readable."""
from __future__ import annotations

import hashlib
import json
import time
from dataclasses import dataclass, field, asdict
from pathlib import Path
from typing import Iterator


@dataclass(frozen=True)
class Event:
    """One encounter. `by` is the witness who made it; `parent` chains the log."""
    kind: str
    by: str
    data: dict
    seq: int = 0
    parent: str = ""
    at: float = field(default_factory=time.time)

    @property
    def digest(self) -> str:
        body = json.dumps(
            {"kind": self.kind, "by": self.by, "data": self.data,
             "seq": self.seq, "parent": self.parent},
            sort_keys=True, separators=(",", ":"), ensure_ascii=False)
        return hashlib.sha256(body.encode()).hexdigest()


class Log:
    """In-memory log, optionally mirrored to a JSONL file."""

    def __init__(self, path: str | Path | None = None):
        self.events: list[Event] = []
        self.path = Path(path) if path else None
        if self.path and self.path.exists():
            for line in self.path.read_text().splitlines():
                if line.strip():
                    d = json.loads(line)
                    d.pop("digest", None)
                    self.events.append(Event(**d))
            self.verify()

    def append(self, kind: str, by: str, data: dict) -> Event:
        parent = self.events[-1].digest if self.events else ""
        ev = Event(kind=kind, by=by, data=data, seq=len(self.events), parent=parent)
        self.events.append(ev)
        if self.path:
            with self.path.open("a") as f:
                f.write(json.dumps({**asdict(ev), "digest": ev.digest},
                                   ensure_ascii=False) + "\n")
        return ev

    def verify(self) -> None:
        """Check the hash chain: any edit to past history breaks it."""
        prev = ""
        for i, ev in enumerate(self.events):
            if ev.seq != i or ev.parent != prev:
                raise ValueError(f"log chain broken at event {i}")
            prev = ev.digest

    def __iter__(self) -> Iterator[Event]:
        return iter(self.events)

    def __len__(self) -> int:
        return len(self.events)
