"""Scripted witnesses: simple programs that live in the world.

They exist to test the protocol exactly, the way the research witnesses test
the mathematics, before Claude sessions join on the same protocol.
"""
from __future__ import annotations

from .rules import Proposal
from .witness import Witness
from .world import World


class Grounder(Witness):
    """Looks near a claim for programs that back it but nobody live has witnessed,
    and runs them."""

    def act(self, world: World, claim: str, limit: int = 3) -> list[Proposal]:
        g = world.grounded()
        props = []
        for r in world.related(claim, "backs", "in"):
            t = r["source"]
            b = world.bodies.get(t, {})
            if t in g or b.get("form") != "program" or not b.get("present"):
                continue
            props.append(self.encounter(world, t))
            if len(props) >= limit:
                break
        return props


class Keeper(Witness):
    """Holds grounded traces that too few witnesses hold."""

    def __init__(self, *a, want: int = 2, **k):
        super().__init__(*a, **k)
        self.want = want

    def act(self, world: World, around: str) -> list[Proposal]:
        g = world.grounded()
        changes = [{"op": "retain", "id": b, "holder": self.id}
                   for b in sorted(self.view(world, around))
                   if b in g and world.bodies[b]["kind"] == "trace"
                   and self.id not in world.holders.get(b, set())
                   and len(world.holders.get(b, set())) < self.want]
        return [self.propose(changes, f"{self.id} keeps {len(changes)} traces")] if changes else []

    def tidy(self, world: World, bid: str) -> Proposal:
        """Drop my copy when someone else also holds it: locally a reasonable call."""
        return self.propose([{"op": "forget", "id": bid, "holder": self.id}],
                            f"{self.id} drops its copy of {bid}")
