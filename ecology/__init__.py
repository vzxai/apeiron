"""Apeiron ecology: a shared graph that witnesses (agents and humans) inhabit.

Every change is an encounter appended to a log. The graph is whatever the log
produces when replayed. Witnesses read locally, propose changes together, and
the rules (grants, joint viability, grounding, safe forgetting) decide what
becomes part of the shared world.
"""
from .log import Log, Event
from .world import World
from .rules import Proposal, Verdict
from .witness import Witness

__all__ = ["Log", "Event", "World", "Proposal", "Verdict", "Witness"]
