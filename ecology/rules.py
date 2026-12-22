"""How changes enter the shared world.

Three findings from the research shape these rules:

* Local checks do not compose (collective_viability). Proposals that each pass
  alone are checked again together before any of them is merged.
* Changes can matter only jointly (S-20261217-012105). A proposal is judged
  as a whole; no change is rejected for having no visible effect by itself.
* Forgetting has the same trap in reverse. Each holder may rightly judge its
  copy redundant, yet simultaneous drops lose the information. Forgets are
  applied one at a time, with the memory invariant rechecked after each.
"""
from __future__ import annotations

import itertools
import uuid
from dataclasses import dataclass, field
from typing import Callable

from .world import World

Invariant = Callable[[World, World], list[str]]   # (before, after) -> problems

_ids = itertools.count()


@dataclass
class Proposal:
    """A set of changes offered together by one or more witnesses."""
    signers: tuple[str, ...]
    changes: list[dict]
    note: str = ""
    id: str = field(default_factory=lambda: f"proposal:{uuid.uuid4().hex[:12]}")


@dataclass
class Verdict:
    accepted: bool
    problems: list[str]
    falls: set[str] = field(default_factory=set)


# ----- the single change vocabulary ---------------------------------------

def _target(ch: dict) -> str:
    op = ch["op"]
    if op == "body":
        return ch["id"]
    if op == "relate":
        return ch["source"]
    if op in ("grant", "revoke"):
        return "grant:" + ch["scope"]
    return ch["id"]


def _event(ch: dict) -> tuple[str, dict]:
    op = ch["op"]
    data = {k: v for k, v in ch.items() if k != "op"}
    return op, data


def apply_change(world: World, by: str, ch: dict) -> None:
    kind, data = _event(ch)
    world.record(kind, by, data)


# ----- invariants ----------------------------------------------------------

def _dangling(w: World) -> set[tuple[str, str]]:
    return {(r["relation"], end) for rs in w.out.values() for r in rs
            for end in (r["source"], r["target"]) if end not in w.bodies}


def no_dangling(before: World, after: World) -> list[str]:
    """No change may leave a relation pointing at a body that does not exist."""
    return [f"relation {rel} would point at missing {end}"
            for rel, end in sorted(_dangling(after) - _dangling(before))]


def memory_kept(min_holders: int = 1) -> Invariant:
    """Every trace someone has chosen to keep must stay held by enough witnesses."""
    def check(before: World, after: World) -> list[str]:
        out = []
        for bid, hs in after.holders.items():
            if len(before.holders.get(bid, ())) >= min_holders:
                live = {h for h in hs if after.live(h)}
                if len(live) < min_holders:
                    out.append(f"{bid} would be held by {len(live)} witnesses, needs {min_holders}")
        return out
    return check


def load_bearing_grounded(before: World, after: World) -> list[str]:
    """Claims marked load-bearing must stay grounded."""
    g = after.grounded()
    return [f"load-bearing {b} would lose its grounds"
            for b, v in after.bodies.items()
            if v.get("load_bearing") and b not in after.withdrawn and b not in g
            and b in before.grounded()]


DEFAULT_INVARIANTS: list[Invariant] = [no_dangling, memory_kept(1), load_bearing_grounded]


# ----- judgement -----------------------------------------------------------

def authorized(world: World, p: Proposal) -> list[str]:
    out = []
    for s in p.signers:
        if not world.live(s):
            out.append(f"{s} is not a live witness")
    for ch in p.changes:
        op = ch["op"]
        tgt = _target(ch)
        if op in ("retain", "forget"):
            if ch.get("holder") not in p.signers:
                out.append(f"only {ch.get('holder')} can change what it holds")
            continue
        if not any(world.may(s, op, tgt) for s in p.signers):
            out.append(f"no signer may {op} {tgt}")
    return out


def judge(world: World, p: Proposal,
          invariants: list[Invariant] = DEFAULT_INVARIANTS) -> Verdict:
    """Judge a proposal as a whole on a scratch copy of the world."""
    problems = authorized(world, p)
    if problems:
        return Verdict(False, problems)
    after = world.scratch()
    by = p.signers[0]
    forgets = [c for c in p.changes if c["op"] == "forget"]
    for ch in p.changes:
        if ch["op"] != "forget":
            apply_change(after, by, ch)
    for inv in invariants:
        problems += inv(world, after)
    # Forgetting: one at a time, rechecking memory after each.
    for ch in forgets:
        step = after.scratch()
        apply_change(step, ch["holder"], ch)
        issues = [x for inv in invariants for x in inv(after, step)]
        if issues:
            problems += [f"forget {ch['id']} by {ch['holder']}: {x}" for x in issues]
        else:
            after = step
    withdrawn = [c["id"] for c in p.changes if c["op"] == "withdraw"]
    falls = world.what_falls(withdrawn) if withdrawn else set()
    return Verdict(not problems, problems, falls)


def merge(world: World, proposals: list[Proposal],
          invariants: list[Invariant] = DEFAULT_INVARIANTS) -> dict[str, Verdict]:
    """Merge concurrent proposals without a central author.

    Each proposal is judged alone, then the accepted ones are judged together,
    because individually viable changes need not be jointly viable. If the
    joint set fails, proposals are admitted greedily in log order and any that
    break the joint world are held back with the reason.
    """
    verdicts = {p.id: judge(world, p, invariants) for p in proposals}
    ok = [p for p in proposals if verdicts[p.id].accepted]
    joint = Proposal(tuple(dict.fromkeys(s for p in ok for s in p.signers)),
                     [c for p in ok for c in p.changes])
    if ok and not judge(world, joint, invariants).accepted:
        admitted: list[Proposal] = []
        for p in ok:
            trial = Proposal(tuple(dict.fromkeys(s for q in admitted + [p] for s in q.signers)),
                             [c for q in admitted + [p] for c in q.changes])
            v = judge(world, trial, invariants)
            if v.accepted:
                admitted.append(p)
            else:
                verdicts[p.id] = Verdict(False, ["passes alone but not together with "
                                                 + ", ".join(q.id for q in admitted)] + v.problems)
        ok = admitted
    for p in proposals:
        v = verdicts[p.id]
        world.record("proposal", p.signers[0],
                     {"id": p.id, "signers": list(p.signers), "changes": p.changes, "note": p.note})
        world.record("verdict", "world", {"proposal": p.id, "accepted": v.accepted,
                                          "problems": v.problems, "falls": sorted(v.falls)})
    for p in ok:
        for ch in p.changes:
            holder = ch.get("holder") if ch["op"] in ("retain", "forget") else None
            apply_change(world, holder or p.signers[0], ch)
    return verdicts
