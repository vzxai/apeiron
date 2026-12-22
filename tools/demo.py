"""Two scripted witnesses share the world, and the rules do their work.

Run: python tools/demo.py
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from ecology import Log, World           # noqa: E402
from ecology.agents import Grounder, Keeper  # noqa: E402
from ecology.rules import Proposal, merge  # noqa: E402

seed = Log(ROOT / "data" / "seed.jsonl")
world = World(Log())
for ev in seed:
    world.record(ev.kind, ev.by, ev.data)

steward = "human:xander"
programs = ROOT / "traces" / "programs"
ada = Grounder("agent:ada", root=programs)
ben = Keeper("agent:ben", root=programs)
cy = Keeper("agent:cy", root=programs)
for w in (ada, ben, cy):
    world.record("body", steward, {"id": w.id, "kind": "agent", "attrs": {"label": w.id}})
for scope, op in (("trace:run:*", "body"), ("trace:run:*", "relate"), ("agent:ada", "relate")):
    world.record("grant", steward, {"to": ada.id, "scope": scope, "op": op})


def show(title, verdicts):
    print(f"\n== {title}")
    for pid, v in verdicts.items():
        print(f"  {pid}: {'accepted' if v.accepted else 'held back'}")
        for p in v.problems:
            print(f"     - {p}")
        if v.falls:
            print(f"     would un-ground: {sorted(v.falls)}")


g0 = world.grounded()
claims = [b for b, v in world.bodies.items() if v["kind"] == "claim"]
print(f"start: {sum(c in g0 for c in claims)} of {len(claims)} claims grounded")

# 1. A witness without a grant cannot write, however true its change.
show("ben tries to record a run he has no grant for",
     merge(world, [ben.propose([{"op": "body", "id": "trace:run:x", "kind": "trace"}])]))

# 2. The review thread that ran everything today ends. What loses its grounds?
reviewer = "agent:claude-witness-review"
falls = world.what_falls([reviewer])
print(f"\n== if {reviewer} leaves, {sum(f in falls for f in claims)} claims and "
      f"{sum(f.startswith('trace:program') for f in falls)} programs lose their grounds")
show("the steward withdraws the review thread",
     merge(world, [Proposal((steward,), [{"op": "withdraw", "id": reviewer}])]))

# ada re-grounds a claim by witnessing the programs that back it herself.
g1 = world.grounded()
target = next(c for c in claims if c not in g1 and c in g0)
show(f"ada encounters the programs behind {target}", merge(world, ada.act(world, target)))
print(f"  {target} grounded again: {target in world.grounded()}")

# 3. ben and cy keep the same traces, then each tidies its copy at the same time.
merge(world, ben.act(world, target) + cy.act(world, target))
held = sorted(b for b, hs in world.holders.items() if {ben.id, cy.id} <= hs)
bid = held[0]
show(f"ben and cy both drop {bid} at once (each sees the other still holds it)",
     merge(world, [ben.tidy(world, bid), cy.tidy(world, bid)]))
print(f"  holders of {bid}: {sorted(world.holders[bid])}")

# 4. Grounds now rest on ada alone. What falls if she leaves?
print(f"\n== if ada were withdrawn now, these would lose their grounds:")
print("  ", sorted(world.what_falls([ada.id])) or "nothing")

world.log.verify()
print(f"\nlog: {len(world.log)} events, hash chain intact")
