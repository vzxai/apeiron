"""The shared world: what the encounter log produces when replayed.

Bodies are anything in the world: witnesses (agents and humans), traces they
leave (programs, run records, notes), sources and claims. Relations connect
bodies. Grants say who may change what. Withdrawn bodies stay in history but
stop counting as grounds.
"""
from __future__ import annotations

import copy
from collections import defaultdict
from fnmatch import fnmatchcase
from typing import Iterable

from .log import Event, Log

WITNESS_KINDS = {"agent", "human"}


class World:
    def __init__(self, log: Log | None = None):
        self.log = log if log is not None else Log()
        self.bodies: dict[str, dict] = {}
        self.out: dict[str, list[dict]] = defaultdict(list)
        self.inn: dict[str, list[dict]] = defaultdict(list)
        self.grants: dict[str, set[tuple[str, str]]] = defaultdict(set)
        self.withdrawn: set[str] = set()
        self.holders: dict[str, set[str]] = defaultdict(set)
        for ev in self.log:
            self._apply(ev)

    # ----- replay -------------------------------------------------------
    def _apply(self, ev: Event) -> None:
        d = ev.data
        k = ev.kind
        if k == "body":
            b = self.bodies.setdefault(d["id"], {"id": d["id"], "kind": d["kind"]})
            b.update(d.get("attrs", {}))
            b.setdefault("born", ev.seq)
            b.setdefault("by", ev.by)
        elif k == "relate":
            r = {"source": d["source"], "target": d["target"],
                 "relation": d["relation"], "by": ev.by, "seq": ev.seq,
                 **d.get("attrs", {})}
            self.out[r["source"]].append(r)
            self.inn[r["target"]].append(r)
        elif k == "grant":
            self.grants[d["to"]].add((d["scope"], d["op"]))
        elif k == "revoke":
            self.grants[d["to"]].discard((d["scope"], d["op"]))
        elif k == "withdraw":
            self.withdrawn.add(d["id"])
        elif k == "retain":
            self.holders[d["id"]].add(d["holder"])
        elif k == "forget":
            self.holders[d["id"]].discard(d["holder"])
        # "proposal" and "verdict" events are history only.

    def record(self, kind: str, by: str, data: dict) -> Event:
        ev = self.log.append(kind, by, data)
        self._apply(ev)
        return ev

    def scratch(self) -> "World":
        """A detached copy for checking what a change would do."""
        w = World.__new__(World)
        w.log = Log()
        w.log.events = list(self.log.events)
        for attr in ("bodies", "out", "inn", "grants", "withdrawn", "holders"):
            setattr(w, attr, copy.deepcopy(getattr(self, attr)))
        return w

    # ----- reading ------------------------------------------------------
    def live(self, bid: str) -> bool:
        return bid in self.bodies and bid not in self.withdrawn

    def witnesses(self) -> list[str]:
        return [b for b, v in self.bodies.items()
                if v["kind"] in WITNESS_KINDS and b not in self.withdrawn]

    def related(self, bid: str, relation: str | None = None,
                direction: str = "out") -> list[dict]:
        rs = self.out[bid] if direction == "out" else self.inn[bid]
        return [r for r in rs if relation is None or r["relation"] == relation]

    def may(self, who: str, op: str, target: str) -> bool:
        """Authorization is separate from existence: a body existing grants nothing."""
        if not self.live(who):
            return False
        return any(o in (op, "*") and fnmatchcase(target, s)
                   for s, o in self.grants.get(who, ()))

    def neighbourhood(self, centre: str, radius: int = 1) -> set[str]:
        seen = {centre}
        frontier = {centre}
        for _ in range(radius):
            nxt = set()
            for b in frontier:
                for r in self.out[b]:
                    nxt.add(r["target"])
                for r in self.inn[b]:
                    nxt.add(r["source"])
            frontier = nxt - seen
            seen |= frontier
        return seen

    # ----- grounding ----------------------------------------------------
    def grounded(self) -> set[str]:
        """Least fixed point of grounding.

        A source is grounded while live. A trace is grounded when a live
        witness has witnessed it with a passing outcome. A claim is grounded
        when some grounded body backs it, every claim it depends on is
        grounded, and no live witness disputes it.
        """
        g: set[str] = set()
        for b, v in self.bodies.items():
            if b in self.withdrawn:
                continue
            if v["kind"] == "source":
                g.add(b)
            elif v["kind"] == "trace":
                for r in self.inn[b]:
                    if (r["relation"] == "witnessed" and self.live(r["source"])
                            and self.bodies[r["source"]]["kind"] in WITNESS_KINDS
                            and r.get("outcome") == "pass"):
                        g.add(b)
                        break
        claims = [b for b, v in self.bodies.items()
                  if v["kind"] == "claim" and b not in self.withdrawn]
        contested = {c for c in claims if any(
            r["relation"] == "witnessed" and r.get("outcome") == "dispute"
            and self.live(r["source"]) for r in self.inn[c])}
        changed = True
        while changed:
            changed = False
            for c in claims:
                if c in g or c in contested:
                    continue
                backed = any(r["source"] in g for r in self.inn[c]
                             if r["relation"] == "backs")
                deps = [r["target"] for r in self.out[c] if r["relation"] == "depends_on"]
                if backed and all(d in g for d in deps):
                    g.add(c)
                    changed = True
        return g

    def what_falls(self, withdraw: Iterable[str]) -> set[str]:
        """Bodies that stop being grounded if these are withdrawn."""
        before = self.grounded()
        w = self.scratch()
        w.withdrawn |= set(withdraw)
        return before - w.grounded() - set(withdraw)
