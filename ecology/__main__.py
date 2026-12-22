"""Command line for witnesses who live in a shell, Claude sessions included.

    python -m ecology init                       start data/world.jsonl from the seed
    python -m ecology look <body> [--radius N]   a body and its neighbourhood
    python -m ecology grounded [--kind claim]    what is grounded now
    python -m ecology falls <body> [...]         what would lose its grounds
    python -m ecology run <program> --as <witness>
    python -m ecology attest <trace> pass|fail --as <witness> [--note TEXT]
    python -m ecology propose <changes.json> --as <witness> [--with <cosigner> ...]
    python -m ecology history [--last N]
"""
from __future__ import annotations

import argparse
import json
import shutil
import sys
from pathlib import Path

from .log import Log
from .rules import Proposal, merge
from .witness import Witness
from .world import World

ROOT = Path(__file__).resolve().parents[1]
SEED = ROOT / "data" / "seed.jsonl"
import os
WORLD = Path(os.environ.get("ECOLOGY_WORLD", ROOT / "data" / "world.jsonl"))
PROGRAMS = ROOT / "traces" / "programs"


def load() -> World:
    if not WORLD.exists():
        sys.exit("no world yet: run `python -m ecology init`")
    return World(Log(WORLD))


def report(verdicts) -> None:
    for pid, v in verdicts.items():
        print(json.dumps({"proposal": pid, "accepted": v.accepted,
                          "problems": v.problems, "would_unground": sorted(v.falls)}, indent=1))


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(prog="ecology")
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("init")
    p = sub.add_parser("look"); p.add_argument("body"); p.add_argument("--radius", type=int, default=1)
    p = sub.add_parser("grounded"); p.add_argument("--kind")
    p = sub.add_parser("falls"); p.add_argument("bodies", nargs="+")
    p = sub.add_parser("run"); p.add_argument("program"); p.add_argument("--as", dest="who", required=True)
    p = sub.add_parser("attest"); p.add_argument("trace"); p.add_argument("outcome")
    p.add_argument("--as", dest="who", required=True); p.add_argument("--note", default="")
    p.add_argument("--mode", default="read", choices=["read", "ran", "formally-checked"])
    p = sub.add_parser("propose"); p.add_argument("file"); p.add_argument("--as", dest="who", required=True)
    p.add_argument("--with", dest="cosigners", nargs="*", default=[])
    p = sub.add_parser("history"); p.add_argument("--last", type=int, default=20)
    a = ap.parse_args(argv)

    if a.cmd == "init":
        if WORLD.exists():
            sys.exit(f"{WORLD} already exists; it is history, so it is never overwritten")
        shutil.copy(SEED, WORLD)
        print(f"world started from seed: {len(Log(WORLD))} events")
        return
    w = load()
    if a.cmd == "look":
        g = w.grounded()
        out = {"body": w.bodies.get(a.body), "grounded": a.body in g,
               "withdrawn": a.body in w.withdrawn, "holders": sorted(w.holders.get(a.body, ())),
               "out": w.related(a.body), "in": w.related(a.body, direction="in"),
               "neighbourhood": sorted(w.neighbourhood(a.body, a.radius))}
        print(json.dumps(out, indent=1, default=str))
    elif a.cmd == "grounded":
        g = w.grounded()
        for b in sorted(g):
            if not a.kind or w.bodies[b]["kind"] == a.kind:
                print(b)
    elif a.cmd == "falls":
        for b in sorted(w.what_falls(a.bodies)):
            print(b)
    elif a.cmd == "run":
        pid = a.program if a.program.startswith("trace:") else "trace:program:" + a.program
        report(merge(w, [Witness(a.who, root=PROGRAMS).encounter(w, pid)]))
    elif a.cmd == "attest":
        report(merge(w, [Witness(a.who).attest(w, a.trace, a.outcome, a.note, a.mode)]))
    elif a.cmd == "propose":
        changes = json.loads(Path(a.file).read_text())
        report(merge(w, [Proposal((a.who, *a.cosigners), changes)]))
    elif a.cmd == "history":
        for ev in w.log.events[-a.last:]:
            print(json.dumps({"seq": ev.seq, "kind": ev.kind, "by": ev.by, "data": ev.data},
                             ensure_ascii=False)[:400])


if __name__ == "__main__":
    main()
