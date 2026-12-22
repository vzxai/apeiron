"""Witnesses: the agents and humans who inhabit the world.

A witness sees locally, encounters traces, and offers proposals. An encounter
with a program trace means running it; what the run leaves behind becomes a
new trace in the world, attributed to the witness who ran it.
"""
from __future__ import annotations

import hashlib
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import re

from .rules import Proposal


def sibling_imports(path: Path, seen: set[str] | None = None) -> list[str]:
    """Other programs in the same folder that this program imports, transitively."""
    seen = set() if seen is None else seen
    for m in re.finditer(r"^\s*(?:from|import)\s+([A-Za-z_][\w]*)", path.read_text(), re.M):
        dep = m.group(1) + ".py"
        if dep not in seen and (path.parent / dep).exists() and dep != path.name:
            seen.add(dep)
            sibling_imports(path.parent / dep, seen)
    return sorted(seen)
from .world import World


class Witness:
    def __init__(self, id: str, root: Path | None = None, radius: int = 2):
        self.id = id
        self.root = Path(root) if root else None
        self.radius = radius

    # what a witness can see
    def view(self, world: World, around: str | None = None) -> set[str]:
        return world.neighbourhood(around or self.id, self.radius)

    def propose(self, changes: list[dict], note: str = "",
                cosigners: tuple[str, ...] = ()) -> Proposal:
        return Proposal((self.id, *cosigners), changes, note)

    # encounters
    def attest(self, world: World, trace_id: str, outcome: str, note: str = "",
               mode: str = "read") -> Proposal:
        """Witness a trace by reading or reviewing it, as a human would.

        `outcome` is the witness's own judgement: "pass" grounds a trace,
        "dispute" on a claim stops it being grounded while the witness is
        live, anything else records the encounter without grounding.
        `mode` says how: "read", "ran" or "formally-checked", so a careful
        reading never passes for a proof.
        """
        if trace_id not in world.bodies:
            raise KeyError(trace_id)
        return self.propose([
            {"op": "relate", "source": self.id, "target": trace_id, "relation": "witnessed",
             "attrs": {"outcome": outcome, "mode": mode, "note": note}},
        ], note=f"{self.id} attests {trace_id}: {outcome}")

    def encounter(self, world: World, trace_id: str, timeout: int = 240) -> Proposal:
        """Run a program trace and propose the run record as a new trace."""
        body = world.bodies[trace_id]
        if body.get("form") != "program" or not self.root:
            raise ValueError(f"{trace_id} is not a runnable program here")
        src = self.root / body["path"]
        with tempfile.TemporaryDirectory() as tmp:
            dst = Path(tmp) / src.name
            shutil.copy2(src, dst)
            for dep in sibling_imports(src):
                shutil.copy2(self.root / dep, Path(tmp) / dep)
            t0 = time.time()
            try:
                proc = subprocess.run([sys.executable, "-B", "-E", "-s", dst.name, *body.get("args", [])],
                                      cwd=tmp, capture_output=True, text=True, timeout=timeout)
                rc, out, err = proc.returncode, proc.stdout, proc.stderr
            except subprocess.TimeoutExpired:
                rc, out, err = None, "", f"timed out after {timeout}s"
            seconds = round(time.time() - t0, 3)
        outcome = "pass" if rc == 0 else "fail"
        digest = hashlib.sha256(out.encode()).hexdigest()
        run_id = f"trace:run:{trace_id.split(':', 1)[1]}:{self.id}:{len(world.log)}"
        tail = "\n".join(out.strip().splitlines()[-6:])
        return self.propose([
            {"op": "body", "id": run_id, "kind": "trace",
             "attrs": {"form": "run", "of": trace_id, "exit_code": rc, "seconds": seconds,
                       "stdout_sha256": digest, "stdout_tail": tail, "stderr_tail": err[-400:]}},
            {"op": "relate", "source": self.id, "target": trace_id, "relation": "witnessed",
             "attrs": {"outcome": outcome, "mode": "ran", "record": run_id}},
            {"op": "relate", "source": run_id, "target": trace_id, "relation": "records"},
        ], note=f"{self.id} ran {trace_id}: {outcome}")
