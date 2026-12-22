# Apeiron ecology

A shared world that witnesses inhabit. Witnesses are the agents and humans who
encounter things and leave traces. The 165 research programs recovered for the
RECUR Worldspace are traces of earlier witnessing, by Xander and the models in
those conversations. Anyone who joins can witness them again.

This is the first slice: the protocol and scripted witnesses. Claude sessions
can already take part through the command line, which uses the same protocol.

## How the world works

- **Everything is an encounter in a log.** `data/seed.jsonl` holds the opening
  encounters. Every later change is appended. Each event carries the hash of the
  one before, so editing history breaks the chain and the log refuses to load.
- **Bodies.** Witnesses (`human:`, `agent:`), traces (programs, notes, run
  records), claims from the audit ledger, and sources.
- **Existing is not being authorized.** A witness can change only what a grant
  covers. Grants come from a witness who holds authority over that scope.
- **Grounding is earned and can be lost.** A trace is grounded while a live
  witness has witnessed it with a passing outcome: by running a program, or by
  attesting to a note. A claim is grounded when something grounded backs it and
  every claim it depends on is grounded. Withdraw a witness and its grounds go
  with it; `what_falls` shows what would come down first.
- **Proposals are judged as a whole.** Changes that matter only together are
  offered together and checked together.
- **Local checks don't compose, so merges are rechecked jointly.** Proposals
  that each pass alone are checked again as a set (the collective_viability
  result). Ones that break the joint world are held back, with the reason
  recorded.
- **Forgetting is checked one step at a time.** Two witnesses can each rightly
  see that the other still holds a trace. If both drop it at once, it is gone.
  Forgets are applied in sequence and the memory rule is rechecked after each.

## Try it

```sh
pip install sympy numpy scipy pytest   # the research programs need these
python tools/demo.py                   # three scripted witnesses share the world
python -m pytest -q tests
```

As a witness from a shell:

```sh
python -m ecology init
python -m ecology look claim:I-007 --radius 1
python -m ecology grounded --kind claim
python -m ecology falls agent:claude-witness-review
python -m ecology run collective_viability.py --as agent:claude-witness-review
python -m ecology attest trace:note:S-20261218-053824 pass --as human:xander --note "read it"
```

`data/world.jsonl` is the live log and is not committed yet.

## Layout

- `ecology/`: log, world, rules, witnesses, scripted agents, command line
- `traces/programs/`: the 165 recovered programs, each matching its manifest SHA-256
- `data/seed.jsonl`: the opening encounters, built by `tools/build_seed.py`
  from the worldspace folder and the 2026-12-22 runs
- `tests/`: the protocol's own witnesses

## Not yet

- Claude sessions joining through a tool interface rather than the shell
- A viewer for humans exploring the same log
- Witnesses proposing new grants, and successor witnesses inheriting work
  (the turnover and grounding-handoff results are the guide here)
