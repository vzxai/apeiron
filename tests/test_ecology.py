import json

import pytest

from ecology import Log, World, Witness
from ecology.rules import Proposal, judge, merge, Verdict


def small_world(tmp_path=None):
    w = World(Log(tmp_path / "log.jsonl" if tmp_path else None))
    s = "human:s"
    w.record("body", s, {"id": s, "kind": "human"})
    w.record("grant", s, {"to": s, "scope": "*", "op": "*"})
    for a in ("agent:a", "agent:b"):
        w.record("body", s, {"id": a, "kind": "agent"})
        w.record("grant", s, {"to": a, "scope": a, "op": "relate"})
    w.record("body", s, {"id": "trace:p", "kind": "trace", "attrs": {"form": "note"}})
    w.record("body", s, {"id": "trace:q", "kind": "trace", "attrs": {"form": "note"}})
    w.record("body", s, {"id": "claim:x", "kind": "claim"})
    w.record("body", s, {"id": "claim:y", "kind": "claim"})
    w.record("relate", s, {"source": "trace:p", "target": "claim:x", "relation": "backs"})
    w.record("relate", s, {"source": "trace:q", "target": "claim:y", "relation": "backs"})
    w.record("relate", s, {"source": "claim:x", "target": "claim:y", "relation": "depends_on"})
    return w


def test_log_chain_detects_tampering(tmp_path):
    w = small_world(tmp_path)
    path = tmp_path / "log.jsonl"
    assert len(Log(path)) == len(w.log)
    lines = path.read_text().splitlines()
    d = json.loads(lines[3]); d["data"]["scope"] = "nothing"; lines[3] = json.dumps(d)
    path.write_text("\n".join(lines) + "\n")
    with pytest.raises(ValueError):
        Log(path)


def test_existence_is_not_authorization():
    w = small_world()
    a = Witness("agent:a")
    v = judge(w, a.propose([{"op": "body", "id": "claim:z", "kind": "claim"}]))
    assert not v.accepted and "no signer may body claim:z" in v.problems[0]
    w.record("grant", "human:s", {"to": "agent:a", "scope": "claim:*", "op": "body"})
    assert judge(w, a.propose([{"op": "body", "id": "claim:z", "kind": "claim"}])).accepted


def test_grounding_needs_live_witness_and_dependencies():
    w = small_world()
    a, b = Witness("agent:a"), Witness("agent:b")
    merge(w, [a.attest(w, "trace:p", "pass")])
    assert "trace:p" in w.grounded()
    assert "claim:x" not in w.grounded()          # depends on claim:y, still ungrounded
    merge(w, [b.attest(w, "trace:q", "pass")])
    assert {"claim:x", "claim:y"} <= w.grounded()
    assert w.what_falls(["agent:b"]) == {"trace:q", "claim:y", "claim:x"}
    merge(w, [a.attest(w, "trace:q", "fail")])     # a failing encounter grounds nothing
    assert w.what_falls(["agent:b"]) == {"trace:q", "claim:y", "claim:x"}


def test_simultaneous_forgetting_is_caught():
    w = small_world()
    for h in ("agent:a", "agent:b"):
        w.record("retain", h, {"id": "trace:p", "holder": h})
    pa = Proposal(("agent:a",), [{"op": "forget", "id": "trace:p", "holder": "agent:a"}])
    pb = Proposal(("agent:b",), [{"op": "forget", "id": "trace:p", "holder": "agent:b"}])
    assert judge(w, pa).accepted and judge(w, pb).accepted     # each is fine alone
    v = merge(w, [pa, pb])
    assert v[pa.id].accepted and not v[pb.id].accepted
    assert w.holders["trace:p"] == {"agent:b"}


def test_cannot_forget_for_someone_else():
    w = small_world()
    w.record("retain", "agent:b", {"id": "trace:p", "holder": "agent:b"})
    p = Proposal(("agent:a",), [{"op": "forget", "id": "trace:p", "holder": "agent:b"}])
    assert not judge(w, p).accepted


def test_joint_proposal_judged_as_a_whole():
    """A relation to a body that only exists if a co-proposed change lands."""
    w = small_world()
    w.record("grant", "human:s", {"to": "agent:a", "scope": "trace:*", "op": "*"})
    alone = Proposal(("agent:a",), [{"op": "relate", "source": "trace:new", "target": "claim:x",
                                     "relation": "backs"}])
    assert not judge(w, alone).accepted
    together = Proposal(("agent:a",), [{"op": "body", "id": "trace:new", "kind": "trace"}] + alone.changes)
    assert judge(w, together).accepted


def test_load_bearing_claim_protected():
    w = small_world()
    w.record("relate", "agent:a", {"source": "agent:a", "target": "trace:p",
                                   "relation": "witnessed", "attrs": {"outcome": "pass"}})
    w.record("relate", "agent:a", {"source": "agent:a", "target": "trace:q",
                                   "relation": "witnessed", "attrs": {"outcome": "pass"}})
    w.record("body", "human:s", {"id": "claim:x", "kind": "claim", "attrs": {"load_bearing": True}})
    v = judge(w, Proposal(("human:s",), [{"op": "withdraw", "id": "agent:a"}]))
    assert not v.accepted and "claim:x" in v.falls


def test_seed_loads_and_replays():
    from pathlib import Path
    seed = Path(__file__).resolve().parents[1] / "data" / "seed.jsonl"
    w = World(Log(seed))
    progs = [b for b, v in w.bodies.items() if v.get("form") == "program"]
    assert len(progs) == 165
    assert all(w.bodies[p]["present"] for p in progs)


def test_dispute_blocks_grounding_while_disputer_is_live():
    w = small_world()
    a, b = Witness("agent:a"), Witness("agent:b")
    merge(w, [a.attest(w, "trace:q", "pass")])
    assert "claim:y" in w.grounded()
    merge(w, [b.attest(w, "claim:y", "dispute", "step 3 assumes what it proves")])
    assert "claim:y" not in w.grounded()
    w.record("withdraw", "human:s", {"id": "agent:b"})
    assert "claim:y" in w.grounded()
