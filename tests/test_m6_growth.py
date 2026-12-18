"""Growing polynuclear nodes step by step, and tracing a built one back (M6, D40–D42).

Constructs sit at generic distances on purpose: what is asked of them here is the bonding.
That they relax to proper nodes is measured in `docs/WORKPLAN_M6.md`, not here (no GPU).
"""
from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest

import fixtures as fx
from mofsbu._types import Fidelity, MethodSpec
from mofsbu.assembly.construct import (
    GROW_MODES,
    construct,
    enumerate_constructions,
    is_part_of,
    ligand_block,
    metal_block,
)
from mofsbu.assembly.derive import derive_species, file_derived
from mofsbu.assembly.join import BridgingAtom, IncompatibleJoin, Mono, grow, join
from mofsbu.assembly.persist import store_block, store_construction, to_xyz
from mofsbu.assembly.release import ReleaseRefused, fragment_charge, release_metal
from mofsbu.assembly.trace import TRACEBACK, store_trace, trace_back
from mofsbu.energy.reference import check_balance
from mofsbu.geometry.connectivity import connectivity_check
from mofsbu.geometry.embed import embed_molecule
from mofsbu.geometry.qc import qc
from mofsbu.graph import EdgeType
from mofsbu.graph.from_mol import mol_from_smiles
from mofsbu.identity.keys import l1_graph_hash
from mofsbu.registry import BlobStore, Registry, put_geometry


def _ligand(smiles: str, charge: int, name: str):
    return ligand_block(embed_molecule(mol_from_smiles(smiles), seed=7), charge=charge,
                        name=name)


@pytest.fixture(scope="module")
def formate():
    return _ligand("[O-]C=O", -1, "formate")


@pytest.fixture(scope="module")
def oxide():
    return _ligand("[O-2]", -2, "oxide")


def zinc():
    return metal_block("Zn", 2, cn=4, geometry="tetrahedral", spin_class="ls")


def _symbols(block) -> list[str]:
    return [block.graph.label(i).element for i in block.graph.nodes()]


def _position(block, atom) -> np.ndarray:
    return np.asarray(block.geometry)[list(block.graph.nodes()).index(atom)]


def _clean(block) -> bool:
    rows = {n: k for k, n in enumerate(block.graph.nodes())}
    return qc(_symbols(block), block.geometry,
              {(rows[i], rows[j]) for i, j, _ in block.graph.edges()}).ok


def _metal_distances(block) -> list[float]:
    m = [_position(block, a) for a in block.graph.metals()]
    return [float(np.linalg.norm(a - b)) for i, a in enumerate(m) for b in m[:i]]


@pytest.fixture(scope="module")
def paddlewheel(formate):
    """Grown in one call, from one Cu."""
    cu = metal_block("Cu", 2, cn=6)
    tree = enumerate_constructions(cu, (cu, formate), degree=5, modes=GROW_MODES,
                                   toward=fx.cu_paddlewheel())
    want = l1_graph_hash(fx.cu_paddlewheel())
    return next(c for c in tree if l1_graph_hash(c.block.graph) == want), (cu, formate)


@pytest.fixture(scope="module")
def zn4o(oxide, formate):
    """The metals onto the oxide, then the six formates across them."""
    target = fx.zn4o()
    cores = enumerate_constructions(oxide, (zinc(),), degree=4, modes=("mono", "mu_atom"),
                                    toward=target)
    for leaf in (c for c in cores if len(c.steps) == 4):
        full = [c for c in enumerate_constructions(leaf.block, (formate,), degree=6,
                                                   modes=("mu2",), toward=target)
                if len(c.steps) == 6]
        if full:
            return full[0].block
    pytest.fail("no arrangement of Zn4O took six formates")


# ── one atom, several metals ─────────────────────────────────────────────────

def test_an_oxide_takes_metals_one_at_a_time_at_generic_distances(oxide):
    block = join(oxide, zinc(), [oxide.sites[0]], [zinc().open_vacancies()[0]],
                 mode=Mono()).block
    for n in (2, 3, 4):
        donor = next(s for s in block.sites if not s.is_vacancy)
        metal = zinc()
        block = join(block, metal, [donor], [metal.open_vacancies()[0]],
                     mode=BridgingAtom(n_metals=4)).block
        d = _metal_distances(block)
        assert len(block.graph.metals()) == n
        assert max(d) - min(d) < 1e-6 and 3.0 < d[0] < 3.5, "a tetrahedron has one edge"
    with pytest.raises(IncompatibleJoin, match="already binds 4"):
        donor = next(s for s in block.sites if not s.is_vacancy)
        join(block, metal, [donor], [metal.open_vacancies()[0]], mode=BridgingAtom(n_metals=4))


def test_an_atoms_own_bonds_limit_how_many_metals_it_bridges():
    """Four contacts in all: a water keeps two protons, so it bridges two metals."""
    water = _ligand("O", 0, "water")
    metal = zinc()
    block = join(water, metal, [water.open_donors()[0]], [metal.open_vacancies()[0]],
                 mode=Mono()).block
    donor = next(s for s in block.sites if not s.is_vacancy)
    two = join(block, metal, [donor], [metal.open_vacancies()[0]],
               mode=BridgingAtom(n_metals=2)).block
    assert len(two.graph.metals()) == 2 and _clean(two)
    with pytest.raises(IncompatibleJoin, match="at most 2"):
        join(block, metal, [donor], [metal.open_vacancies()[0]], mode=BridgingAtom(n_metals=3))


def test_the_first_metal_is_an_ordinary_join(oxide):
    metal = zinc()
    with pytest.raises(IncompatibleJoin, match="`Mono`"):
        join(oxide, metal, [oxide.sites[0]], [metal.open_vacancies()[0]],
             mode=BridgingAtom(n_metals=4))


# ── growth ───────────────────────────────────────────────────────────────────

def test_grow_reaches_the_paddlewheel_and_replays_it(paddlewheel):
    leaf, (cu, formate) = paddlewheel
    assert [s["mode"] for s in leaf.steps] == ["mm", "mu2", "mu2", "mu2", "mu2"]
    assert _clean(leaf.block)
    again = construct(cu, (cu, formate), leaf)
    assert np.array_equal(again.block.geometry, leaf.block.geometry)


def test_grow_reaches_the_oxo_centred_zn4o(zn4o):
    assert l1_graph_hash(zn4o.graph) == l1_graph_hash(fx.zn4o())
    assert zn4o.graph.net_charge() == 0 and _clean(zn4o)


def test_metals_repeated_on_one_atom_are_separate_constructions(oxide):
    """The same metal joined twice records the same step, and must not read as once."""
    tree = enumerate_constructions(oxide, (zinc(),), degree=3, modes=("mono", "mu_atom"),
                                   toward=fx.zn4o())
    assert {len(c.block.graph.metals()) for c in tree} == {1, 2, 3}


def test_growth_toward_a_node_keeps_only_parts_of_it(formate):
    cu = metal_block("Cu", 2, cn=6)
    for result in grow(cu, (cu, formate), degree=2, toward=fx.cu_paddlewheel()):
        assert is_part_of(result.block.graph, fx.cu_paddlewheel())


def test_the_paddlewheel_one_piece_at_a_time_becomes_the_bonded_one(
        formate, paddlewheel, tmp_path):
    """Both routes meet: a relaxation that brings the stepwise node's metals together files it
    as the species the nucleus-first route builds, with a `relaxation` edge between them."""
    cu = metal_block("Cu", 2, cn=5, geometry="square_pyramidal")
    unbonded = fx.cu_paddlewheel()
    unbonded._g.remove_edge(*unbonded.metals())
    tree = enumerate_constructions(cu, (cu, formate), degree=5, modes=("mono", "mu2"),
                                   toward=unbonded)
    block = next(c.block for c in tree
                 if l1_graph_hash(c.block.graph) == l1_graph_hash(unbonded))
    verdict = connectivity_check(_symbols(block), block.geometry, block.graph)
    assert [c.etype for c in verdict.formed] == [EdgeType.METAL_METAL] and not verdict.broken
    derived = derive_species(block.graph, verdict.to_dict())
    assert "1 metal-metal formed" in derived.summary
    assert l1_graph_hash(derived.pieces[0].graph) == l1_graph_hash(fx.cu_paddlewheel())

    reg = Registry(tmp_path / "r.db", BlobStore(tmp_path / "store"))
    reg.migrate()
    nucleus_first = store_construction(reg, paddlewheel[0]).structure_id
    raw = store_block(reg, block)
    relaxed = put_geometry(reg, raw.structure_id, to_xyz(block.graph, block.geometry),
                           fidelity=Fidelity.ML, method=MethodSpec(
                               code="test", code_version="0", method="stand-in"),
                           canonical_order=raw.canonical_order)
    filed = file_derived(reg, relaxed.id)
    assert filed["filed"] == [nucleus_first] and filed["created"] == [False]


# ── taking one apart ─────────────────────────────────────────────────────────

def test_a_released_metal_takes_its_charge_and_spin_and_leaves_open_vertices(paddlewheel):
    dimer = next(b for b in trace_back(paddlewheel[0].block).species.values()
                 if len(b.graph) == 2)
    out = release_metal(dimer, dimer.graph.metals()[0])
    for side in (out.block, out.ligand):
        assert (side.graph.net_charge(), side.graph.multiplicity) == (2, 2)
        assert len(side.open_vacancies()) == 6


def test_a_coupled_spin_is_not_divided_up(paddlewheel):
    dimer = next(b for b in trace_back(paddlewheel[0].block).species.values()
                 if len(b.graph) == 2)
    singlet = replace(dimer, graph=dimer.graph.with_multiplicity(1))
    with pytest.raises(ReleaseRefused, match="spins added"):
        release_metal(singlet, singlet.graph.metals()[0])


@pytest.mark.parametrize("smiles, charge", [("[O-]C=O", -1), ("[O-2]", -2), ("O", 0),
                                            ("[O-]c1ccccc1", -1), ("[OH-]", -1)])
def test_a_ligands_charge_is_read_from_its_bonds(smiles, charge):
    g = _ligand(smiles, charge, "x").graph
    assert fragment_charge(g, g.nodes()) == charge


def test_a_trace_ends_at_free_metals_and_ligands(zn4o):
    trace = trace_back(zn4o)
    assert not trace.capped
    assert all("holds the rest together" in why for why in trace.refusals)
    made = {s.product for s in trace.steps}
    free = {k: b for k, b in trace.species.items() if k not in made}
    assert sorted(str(dict(b.graph.element_counts())) for b in free.values()) == [
        "{'O': 1}", "{'O': 2, 'C': 1, 'H': 1}", "{'Zn': 1}"]


def test_a_stored_trace_is_balanced_and_meets_what_growth_stored(tmp_path, paddlewheel):
    reg = Registry(tmp_path / "r.db", BlobStore(tmp_path / "store"))
    reg.migrate()
    leaf = paddlewheel[0]
    grown = store_construction(reg, leaf)
    trace = trace_back(leaf.block)
    ids = store_trace(reg, trace, target_id=grown.structure_id)
    assert ids[trace.target] == grown.structure_id and len(set(ids.values())) == 7
    edges = [int(r[0]) for r in reg.conn.execute(
        "SELECT r.id FROM reactions r JOIN reaction_reagents x ON x.reaction_id = r.id "
        "WHERE r.kind = ? GROUP BY r.id", (TRACEBACK,))]
    assert len(edges) == len(trace.steps) == 5
    assert all(check_balance(reg, e).balanced for e in edges)
    store_trace(reg, trace, target_id=grown.structure_id)          # again: nothing new
    assert reg.conn.execute("SELECT count(*) FROM reactions r WHERE r.kind = ? AND EXISTS "
                            "(SELECT 1 FROM reaction_reagents x WHERE x.reaction_id = r.id)",
                            (TRACEBACK,)).fetchone()[0] == 5
