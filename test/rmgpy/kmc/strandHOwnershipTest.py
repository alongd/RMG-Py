"""An H moved within one strand must follow its new carbon through a later cut."""

from rmgpy.kmc.event_record import EventRecord
from rmgpy.kmc.state import AtomRef, KMCState, Site, Strand

STRAND = "S"
C0, C1, C2, C3, H = "u-c0", "u-c1", "u-c2", "u-c3", "u-h"


def _initial_state():
    """Backbone C0..C3 at positions 0..3, radical on C0, one explicit H on C3."""
    refs = {i: AtomRef(uuid, STRAND, i, "backbone") for i, uuid in enumerate((C0, C1, C2, C3))}
    refs[4] = AtomRef(H, STRAND, 3, "feature")
    edges = {C0: {C1}, C1: {C0, C2}, C2: {C1, C3}, C3: {C2, H}, H: {C3}}
    graph = {
        uuid: {
            "element": "H" if uuid == H else "C",
            "radical": int(uuid == C0),
            "charge": 0,
            "lone_pairs": 0,
            "implicit_hydrogens": 0,
            "edges": {other: "1.0" for other in sorted(neighbors)},
        }
        for uuid, neighbors in edges.items()
    }
    return KMCState([Strand(STRAND, 4, {}, {"C": 4, "H": 1}, 1, refs, graph)])


def _site(state, site_type, uuids):
    """Index a current-state site whose local order is ``uuids``."""
    local = {uuid: index for index, uuid in enumerate(uuids)}
    graph = {}
    for uuid, index in local.items():
        ref = state._ref(uuid)
        node = state.strands[ref.strand_id].atom_graph[uuid]
        graph[index] = {
            **{key: value for key, value in node.items() if key != "edges"},
            "edges": {local[n]: order for n, order in node["edges"].items() if n in local},
            "atom_ref": ref,
            "position": ref.position,
            "role": ref.role,
        }
    return Site(site_type, state._ref(uuids[0]).strand_id, 0, 0, graph)


def _record(event_id, site_type, reactant, operations):
    return EventRecord(
        event_id=event_id,
        arity=1,
        participant_site_types=[site_type],
        reactant_multiplicities=[1],
        atom_map={i: i for i in range(reactant.count(" C "))},
        reactant_graphs=[reactant],
        bond_ops=operations,
    )


def _radical(atom, value):
    return {"action": "set_radical", "atom": atom, "value": value}


def _misplaced_h(state):
    """H atoms not owned by the strand of their bonded heavy atom."""
    owners = state._uuid_owners()
    return sorted(
        (uuid, owners[uuid], owners[neighbor])
        for strand in state.strands.values()
        for uuid, node in strand.atom_graph.items()
        if node["element"] == "H"
        for neighbor in node["edges"]
        if owners[neighbor] != owners[uuid]
    )


def _unanchored_h(state):
    """H atoms whose position is not their bonded heavy atom's position."""
    return sorted(
        (uuid, state._ref(uuid).position, state._ref(neighbor).position)
        for strand in state.strands.values()
        for uuid, node in strand.atom_graph.items()
        if node["element"] == "H"
        for neighbor in node["edges"]
        if state._ref(neighbor).position != state._ref(uuid).position
    )


def test_same_strand_h_shift_then_cut_keeps_h_with_its_carbon():
    state = _initial_state()

    # 1,4-H shift within the strand: H leaves C3 (position 3) for the C0 radical (position 0).
    shift = _record(
        "evt_h14",
        "radical_end",
        "1 C u1 p0 c0 {2,S}\n2 C u0 p0 c0 {1,S} {3,S}\n"
        "3 C u0 p0 c0 {2,S} {4,S}\n4 C u0 p0 c0 {3,S} {5,S}\n5 H u0 p0 c0 {4,S}",
        [
            {"action": "break", "atoms": [3, 4]},
            {"action": "form", "atoms": [0, 4], "order": "1.0"},
            _radical(0, 0),
            _radical(3, 1),
        ],
    )
    state.apply(shift, [_site(state, "radical_end", [C0, C1, C2, C3, H])])
    assert len(state.strands) == 1

    # Beta-scission at the C3 radical cuts C1-C2, between the H's old and new positions.
    scission = _record(
        "evt_beta",
        "radical_mid",
        "1 C u0 p0 c0 {2,S} {5,S}\n2 C u0 p0 c0 {1,S} {3,S}\n"
        "3 C u0 p0 c0 {2,S} {4,S}\n4 C u1 p0 c0 {3,S}\n5 H u0 p0 c0 {1,S}",
        [
            {"action": "break", "atoms": [1, 2]},
            {"action": "change", "atoms": [2, 3], "order": "2.0"},
            _radical(3, 0),
            _radical(1, 1),
        ],
    )
    entry = state.apply(scission, [_site(state, "radical_mid", [C0, C1, C2, C3, H])])
    assert entry.derived_cut_offsets == (1,)
    assert len(state.strands) == 2

    assert _misplaced_h(state) == []
    assert _unanchored_h(state) == []
    assert state._ref(H).strand_id == state._ref(C0).strand_id == STRAND

    # The next event on the left fragment uses that H; its preflight must accept it.
    back = _record(
        "evt_h12",
        "radical_end",
        "1 C u0 p0 c0 {2,S} {3,S}\n2 C u1 p0 c0 {1,S}\n3 H u0 p0 c0 {1,S}",
        [
            {"action": "break", "atoms": [0, 2]},
            {"action": "form", "atoms": [1, 2], "order": "1.0"},
            _radical(1, 0),
            _radical(0, 1),
        ],
    )
    state.apply(back, [_site(state, "radical_end", [C0, C1, H])])
    assert _misplaced_h(state) == []
    assert _unanchored_h(state) == []
    assert state._ref(H) == AtomRef(H, STRAND, 1, "feature")
