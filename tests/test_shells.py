"""Listing a complex's possible first shells, and the growth steps it needs (D44)."""
from __future__ import annotations

from collections import Counter

import numpy as np
import pytest

from mofsbu.assembly.construct import construct, enumerate_constructions, ligand_block, metal_block
from mofsbu.assembly.join import Mono, join
from mofsbu.assembly.release import fragment_charge
from mofsbu.assembly.shells import first_shells, open_to_octahedral
from mofsbu.assembly.trace import store_trace
from mofsbu.energy.reference import check_balance
from mofsbu.geometry.embed import embed_molecule
from mofsbu.graph.from_mol import mol_from_smiles
from mofsbu.registry import BlobStore, Registry


def _ligand(smiles: str, charge: int, name: str):
    return ligand_block(embed_molecule(mol_from_smiles(smiles), seed=7), charge=charge,
                        name=name)


@pytest.fixture(scope="module")
def water():
    return _ligand("O", 0, "water")


@pytest.fixture(scope="module")
def nitrate():
    return _ligand("[O-][N+](=O)[O-]", -1, "nitrate")


def _on(block, ligand):
    """`ligand` by its first donor on the block's first open vertex."""
    return join(block, ligand, [block.open_vacancies()[0]], [ligand.open_donors()[0]],
                mode=Mono()).block


@pytest.fixture(scope="module")
def complex_(water, nitrate):
    """Square-planar [Cu(NO3)(H2O)3]+: no vertex left for a fifth ligand."""
    block = _on(metal_block("Cu", 2, cn=4, geometry="square_planar"), nitrate)
    for _ in range(3):
        block = _on(block, water)
    return block


def _shell(block) -> tuple[tuple[str, int], ...]:
    """`(ligand's heavy atoms, its metal bonds)` for each ligand, sorted."""
    g = block.graph
    return tuple(sorted(
        ("".join(sorted(g.label(a).element for a in f if g.label(a).element != "H")),
         sum(g.is_metal(b) for a in f for b in g.neighbors(a)))
        for f in g.ligand_fragments()))


def test_growth_can_put_a_ligand_on_by_two_donors(nitrate):
    cu = metal_block("Cu", 2, cn=6)
    tree = enumerate_constructions(cu, [nitrate], degree=1, modes=("chelate",), unique=True)
    assert tree.leaves
    for leaf in tree:
        assert _shell(leaf.block) == (("NOOO", 2),)
    again = construct(cu, [nitrate], tree.leaves[0])
    assert np.array_equal(again.block.geometry, tree.leaves[0].block.geometry)


def test_a_complexs_free_pocket_takes_a_second_metal():
    """The other way round: two donors of the growing block onto a partner's metal (#112)."""
    oxalate = _ligand("[O-]C(=O)C(=O)[O-]", -2, "oxalate")
    cu = metal_block("Cu", 2, cn=4, geometry="square_planar")
    one = enumerate_constructions(cu, [oxalate], degree=1, modes=("chelate",), unique=True)
    two = [c for leaf in one for c in enumerate_constructions(
        leaf.block, [cu], degree=1, modes=("chelate",), unique=True)]
    assert any(_shell(c.block) == (("CCOOOO", 4),) and len(c.block.graph.metals()) == 2
               for c in two)


def test_unique_drops_turned_copies_and_loses_no_species(water, nitrate):
    cu = metal_block("Cu", 2, cn=6)
    every = enumerate_constructions(cu, [water, nitrate], degree=2)
    few = enumerate_constructions(cu, [water, nitrate], degree=2, unique=True)
    assert len(few) < len(every) / 10
    assert {_shell(c.block) for c in few} == {_shell(c.block) for c in every}


def test_a_planar_metal_opens_its_axial_vertices_and_a_tetrahedral_one_does_not(
        complex_, water):
    opened = open_to_octahedral(complex_).open_vacancies()
    assert len(opened) == 2
    metal = complex_.graph.metals()[0]
    nodes = list(complex_.graph.nodes())
    xyz = np.asarray(complex_.geometry)
    for vertex in opened:
        for n in complex_.graph.neighbors(metal):
            bond = xyz[nodes.index(n)] - xyz[nodes.index(metal)]
            cos = np.dot(bond, vertex.frame["axis"]) / np.linalg.norm(bond)
            assert abs(cos) < 0.1, "an axial vertex is perpendicular to the plane"
    zn = metal_block("Zn", 2, cn=4, geometry="tetrahedral", spin_class="ls")
    for _ in range(4):
        zn = _on(zn, water)
    assert not open_to_octahedral(zn).open_vacancies()


def test_first_shells_lists_losses_additions_and_rebinding(complex_, water):
    shells = first_shells(complex_, [water], losses=1)
    found = {_shell(v[0]) for v in shells.arrangements.values()}
    w, n1, n2 = ("O", 1), ("NOOO", 1), ("NOOO", 2)
    assert {(n1, w, w, w),                 # as built
            (n1, w, w),                    # a water gone
            (w, w, w),                     # the nitrate gone
            (n1, w, w, w, w),              # a fifth ligand on an axial vertex
            (w, w, w, w),                  # nitrate swapped for water
            (n2, w, w, w)} <= found        # nitrate by two oxygens
    assert not shells.trace.capped


def test_every_first_shell_step_is_stored_as_a_balanced_reaction(tmp_path, complex_, water):
    reg = Registry(tmp_path / "r.db", BlobStore(tmp_path / "store"))
    reg.migrate()
    trace = first_shells(complex_, [water], losses=1, additions=1).trace
    store_trace(reg, trace)
    edges = [(int(r[0]), r[1]) for r in reg.conn.execute(
        "SELECT DISTINCT r.id, r.kind FROM reactions r JOIN reaction_reagents x "
        "ON x.reaction_id = r.id")]
    assert Counter(k for _, k in edges) == Counter(s.kind for s in trace.steps)
    assert all(check_balance(reg, e).balanced for e, _ in edges)


def test_a_nitrates_charge_is_read_from_its_bonds(nitrate):
    assert fragment_charge(nitrate.graph, nitrate.graph.nodes()) == -1
