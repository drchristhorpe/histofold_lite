"""JSON-in / JSON-out entry points used by the browser worker (worker.js).

Kept separate from the engine so the engine API mirrors
``histo_contacts.ContactMapper`` exactly.
"""

from __future__ import annotations

import json
import time

from .engine import ContactMapper

_state: dict = {}


def load(args_json: str) -> str:
    """Parse a structure. args: {"text": str, "filename": str}"""
    args = json.loads(args_json)
    t0 = time.perf_counter()
    cm = ContactMapper(args["text"], args.get("filename", ""))
    _state["mapper"] = cm
    _state["filename"] = args.get("filename", "")
    return json.dumps({
        "filename": _state["filename"],
        "n_atoms": len(cm.structure.names),
        "chains": cm.chains(),
        "has_hydrogens": cm.has_hydrogens,
        "untyped_residues": cm.untyped_residues,
        "seconds": round(time.perf_counter() - t0, 3),
    })


def run(args_json: str) -> str:
    """Compute a contact map. args: {"query": str, "target": [str], "distance": float}"""
    args = json.loads(args_json)
    cm: ContactMapper = _state["mapper"]
    t0 = time.perf_counter()
    rows = cm.contact_map(args["query"], list(args["target"]), distance=float(args["distance"]))
    # residues of the query selection, in chain order, for the map's rows
    from .selectors import parse_query

    query_residues = []
    seen = set()
    for part in parse_query(args["query"]):
        for r in cm._residues_for_part(part):
            if r.key in seen:
                continue
            seen.add(r.key)
            query_residues.append({"chain": r.chain, "resnum": r.resnum, "resname": r.resname})
    return json.dumps({
        "rows": rows,
        "query_residues": query_residues,
        "seconds": round(time.perf_counter() - t0, 3),
    })
