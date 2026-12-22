"""Build the seed log from the RECUR Worldspace v0.2 folder.

Usage: python tools/build_seed.py <worldspace_v0_2 dir> <run_summary.csv>

Writes data/seed.jsonl: the opening encounters of the world. Programs found
in traces/programs/ become runnable traces; manifest entries not found there
are recorded as missing traces, so they appear as gaps that fill in later.
"""
import csv
import hashlib
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ecology.log import Log  # noqa: E402

FAMILIES = {
    "observation synthesis and repair": "grounded_parity_synthesis verification_frontier_3x3 blind_subspace_repair two_comparison_repair common_image_minimax evaluation_geometry two_comparison_frontier",
    "collective and individual": "collective_viability collective_restoration coupled_synchronization feedback_synchronization_frontier coupled_history_transport coupled_repertoire_witness certificate_encounters certificate_transport certificate_quotient interleaved_feedback_witness interleaving_amplification reactivation_witness shared_history_profiles repertoire_retention",
    "grounding and turnover": "grounding_network grounding_handoff transport_witness obsolescence_witness temporal_closure temporal_cut_witness turnover_witness heterogeneous_turnover_witness realization_turnover_witness materialization_witness importance_witness synthesis_handoff_witness",
    "jurisdiction and grants": "contextual_jurisdiction guarded_jurisdiction jurisdiction_orientation persistent_jurisdiction nonmonotone_jurisdiction situated_negation produced_grant_basis operator_dependency restricted_grant_geometry amplified_distinctions incremental_comparison_basis",
    "succession and preparation": "bridge_synthesis_witness forest_preparation_witness forest_projection_theorem forest_reentry forest_slack_matching mixed_forest_theorem advice_instrument_witness robust_advice_witness anticipatory_instruments limited_anticipation checkpoint_reactivation nonrigid_checkpoint_witness partial_checkpoint_entropy weighted_checkpoint_inventory factorial_interleaving contextual_regeneration continuation_extension shared_instrument_frontier projective_instrument_history heterogeneous_uncertainty recovery_witness_profile witness_instrument_tradeoff repertoire_budget_witness parallel_preparation_witness",
    "discrete geometry": "four_projection_search four_projection_verify switching_construction",
}
fam = {f"{n}.py": k for k, v in FAMILIES.items() for n in v.split()}
ALGEBRA_PREFIX = ("boundary_", "differential_", "filtered_", "equivariant_", "extension_",
                  "faithful_", "feedback_direction", "excursion_", "consequential_",
                  "arithmetic_depth", "excess_", "threshold_", "ideal_", "intervention_",
                  "module_", "nonlinear_", "operational_", "optimal_work", "orbit_",
                  "polynomial_", "quotient_", "radical_", "low_order", "historical_",
                  "rectangle_", "restricted_carry", "retrospective_", "uniform_arithmetic")


def family(name: str) -> str:
    if name in fam:
        return fam[name]
    if name.startswith(ALGEBRA_PREFIX):
        return "encounter algebra"
    return "number theory and material polytopes"


def main(ws: Path, runs_csv: Path) -> None:
    nodes = {r["id"]: r for r in csv.DictReader(open(ws / "nodes.csv"))}
    edges = list(csv.DictReader(open(ws / "edges.csv")))
    manifest = {r["filename"]: r for r in csv.DictReader(open(ws / "witness_manifest.csv"))}
    runs = {r["filename"]: r for r in csv.DictReader(open(runs_csv))}
    out = ROOT / "data" / "seed.jsonl"
    out.unlink(missing_ok=True)
    log = Log(out)
    add = log.append

    steward, reviewer, history = "human:xander", "agent:claude-witness-review", "agent:chatgpt-sessions"
    add("body", steward, {"id": steward, "kind": "human", "attrs": {"label": "Xander", "role": "steward"}})
    add("grant", steward, {"to": steward, "scope": "*", "op": "*"})
    add("body", steward, {"id": reviewer, "kind": "agent",
                          "attrs": {"label": "Claude (witness review thread, 2026-12-22)"}})
    add("body", steward, {"id": history, "kind": "agent",
                          "attrs": {"label": "ChatGPT sessions where the research was produced",
                                    "note": "historical witness; does not act in this world"}})
    for w in (reviewer,):
        for scope, op in (("trace:run:*", "body"), ("trace:run:*", "relate"), (w, "relate")):
            add("grant", steward, {"to": w, "scope": scope, "op": op})

    notes = set()
    # Source notes: traces of past dialogue, grounded only once someone reviews them.
    for nid, r in nodes.items():
        if r["type"] == "source_note":
            notes.add("trace:note:" + r["source_id"])
            add("body", history, {"id": "trace:note:" + r["source_id"], "kind": "trace",
                                  "attrs": {"form": "note", "label": r["label"][:200],
                                            "sha256": r["sha256"]}})
    # Claims from the audit ledger.
    for nid, r in nodes.items():
        if r["type"] == "claim":
            add("body", steward, {"id": nid, "kind": "claim",
                                  "attrs": {"label": r["label"], "ledger_status": r["status"],
                                            "branch": r["branch"]}})
    # Programs: every manifest entry, present or missing.
    have = {p.name for p in (ROOT / "traces" / "programs").glob("*.py")}
    for name, m in sorted(manifest.items()):
        attrs = {"form": "program", "family": family(name), "sha256": m["sha256"],
                 "present": name in have}
        if name in have:
            data = (ROOT / "traces" / "programs" / name).read_bytes()
            assert hashlib.sha256(data).hexdigest() == m["sha256"], name
            attrs["path"] = name
            if name == "verification_frontier_3x3.py":
                attrs["args"] = ["--quick"]
        add("body", history, {"id": "trace:program:" + name, "kind": "trace", "attrs": attrs})
    from ecology.witness import sibling_imports
    for name in sorted(have):
        for dep in sibling_imports(ROOT / "traces" / "programs" / name):
            add("relate", steward, {"source": "trace:program:" + name,
                                    "target": "trace:program:" + dep, "relation": "imports"})
    for name in manifest:
        add("relate", steward, {"source": steward, "target": "trace:program:" + name,
                                "relation": "co-produced",
                                "attrs": {"with": history}})
    # Relations carried over from the worldspace.
    def tid(x):
        if x.startswith("witness:"):
            return "trace:program:" + x.split(":", 1)[1]
        if x.startswith("source:"):
            return "trace:note:" + x.split(":", 1)[1]
        return x
    known = set()
    for e in edges:
        s, t, rel = e["source"], e["target"], e["relation"]
        if rel in ("has_witness_reference", "finite_rerun_reported") and s.startswith("claim:"):
            key = (tid(t), s, "backs")
        elif rel == "documented_by" and s.startswith("claim:") and t.startswith("source:"):
            key = (tid(t), s, "backs")
        elif rel in ("depends_on", "uses_result_from") and s.startswith("claim:") and t.startswith("claim:"):
            key = (s, t, "depends_on")
        elif rel == "mentions_witness":
            key = (tid(s), tid(t), "mentions")
        else:
            continue
        if key in known:
            continue
        known.add(key)
        for end in key[:2]:
            if end.startswith("trace:note:") and end not in notes:
                notes.add(end)
                add("body", history, {"id": end, "kind": "trace",
                                      "attrs": {"form": "note", "label": end[11:],
                                                "note": "referenced but not in the source index"}})
        add("relate", steward, {"source": key[0], "target": key[1], "relation": key[2]})
    # Today's encounters: the review thread ran every present program.
    for name, r in sorted(runs.items()):
        if name not in have:
            continue
        rid = f"trace:run:program:{name}:{reviewer}:seed"
        outcome = "pass" if r["exit_code"] == "0" else "fail"
        add("body", reviewer, {"id": rid, "kind": "trace",
                               "attrs": {"form": "run", "of": "trace:program:" + name,
                                         "exit_code": int(r["exit_code"]),
                                         "seconds": float(r["seconds"] or 0),
                                         "date": "2026-12-22"}})
        add("relate", reviewer, {"source": reviewer, "target": "trace:program:" + name,
                                 "relation": "witnessed", "attrs": {"outcome": outcome, "record": rid}})
        add("relate", reviewer, {"source": rid, "target": "trace:program:" + name, "relation": "records"})
    print(f"wrote {len(log)} events to {out}")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
