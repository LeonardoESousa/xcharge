import numpy as np
import pytest

from kmc.neb import KB, Edge, FigureKinetics, PairRoute, eyring
from kmc.particles import Interstitial, Vacancy
from kmc.system import System


def model(edges=(), routes=(), gb=(), potential=None):
    s = System()
    x = np.arange(6.0)
    s.set_morph(x, x * 0, x * 0, [0] * 6, cell=np.diag([6.0, 10.0, 10.0]))
    s.neighbor_species = np.full(6, "I")
    s.periodic = True
    s.time_units = "s"
    s.s1 = x * 0
    s.set_rng(2468)
    kinetics = FigureKinetics("I", 300.0, lambda system: (edges, routes, gb), potential)
    kinetics.assign_to_system(s)
    return kinetics, s


def edge(i, j, path, shift=0):
    return Edge(i, j, (shift, 0, 0), "vacancy", path)


def test_images_rates_and_reverse_vectors():
    edges = [edge(0, 3, "c3_EA", shift) for shift in (0, -1)]
    edges += [edge(3, 0, "c3_AE", shift) for shift in (0, 1)]
    k, s = model(edges)
    v = Vacancy(0)
    s.set_particles([v])
    events = list(k.events(v, s))
    assert len(events) == 2
    assert sum(e[0] for e in events) == pytest.approx(2 * eyring(0.34, 300.0))
    forward, dest, hop = events[1]
    hop.action(v, s, dest)
    assert v.Dx == -3 and v.charge == 1
    reverse, dest, back = list(k.events(v, s))[1]
    assert forward / reverse == pytest.approx(np.exp(-0.12 / (KB * 300)))
    back.action(v, s, dest)
    assert v.Dx == 0
    s.set_particles([Interstitial(3)])
    assert list(k.events(v, s)) == []


def test_catalogue_rejects_duplicate_and_missing_reverse():
    with pytest.raises(ValueError, match="Duplicate"):
        model([edge(0, 1, "c1")] * 2)
    with pytest.raises(ValueError, match="Missing reverse"):
        model([edge(0, 1, "c1")])


def test_only_bulk_to_gb_uses_endpoint_drop():
    _, s = model(
        [edge(0, 1, "c3_EA"), edge(1, 0, "i4")],
        gb=[1],
        potential=lambda sys: np.array([0.0, -0.10, 0.0, 0.0, 0.0, 0.0]),
    )
    assert s.figure_hops["vacancy", 0][0][0] == pytest.approx(eyring(0.24, 300.0))
    assert s.figure_hops["vacancy", 1][0][0] == pytest.approx(eyring(0.26, 300.0))


def test_charge_cycle_and_exclusion():
    route = PairRoute(0, 1, 2)
    k, s = model([edge(2, 1, "c1"), edge(1, 2, "c1")], [route])
    assert k.rate(s) == pytest.approx(eyring(0.87, 300.0))
    k.action(s, initial=True)
    (pair,) = s.particles
    assert pair.charge == 2 and k.rate(s) == 0.0
    blocker = Vacancy(2)
    s.set_particles([blocker])
    assert [a.kind for _, _, a in k.events(pair, s)] == ["heal"]
    s.remove(blocker)
    channels = {a.kind: (rate, dest, a) for rate, dest, a in k.events(pair, s)}
    rate, dest, action = channels["escape"]
    assert rate == pytest.approx(eyring(0.26, 300.0))
    action.action(pair, s, dest)
    vacancy, interstitial = s.particles
    assert (vacancy.position, interstitial.position) == (2, 0)
    assert (vacancy.charge, interstitial.charge) == (1, -1)
    ((rate, dest, bind),) = k.events(vacancy, s)
    assert rate == pytest.approx(eyring(0.72, 300.0), abs=0)
    bind.action(vacancy, s, dest)
    (neutral,) = s.particles
    assert neutral.charge == 0 and neutral.ghost_site == 1 and s.mats[1] == 999
    (heal,) = [a for _, _, a in k.events(neutral, s) if a.kind == "heal"]
    heal.action(neutral, s, neutral.position)
    assert not s.particles and s.mats[1] == 0


def test_seeded_weighted_initialization_uses_formation_energies():
    k, s = model(routes=[PairRoute(0, 1, 2), PairRoute(3, 4, 5)], gb=[3])
    k.action(s, num=2, initial=True, formation_energies={"gb": 0.0, "bulk": 100.0})
    assert [p.position for p in s.particles] == [3, 0]


def test_cycle_audit_detects_uncompensated_crossing():
    from kmc.neb import balance_residual

    edges = [
        edge(0, 1, "c1"),
        edge(1, 0, "c1"),
        edge(1, 2, "c1"),
        edge(2, 1, "i3"),
        edge(2, 0, "i3"),
        edge(0, 2, "c1"),
    ]
    _, flat = model(edges, gb=[2])
    assert balance_residual(flat, "vacancy") < 1e-14
    _, biased = model(edges, gb=[2], potential=lambda s: np.arange(6) * -0.01)
    assert balance_residual(biased, "vacancy") == pytest.approx(0.01)


def test_periodic_bulk_geometry_and_plane_rotation():
    from kmc.bulk_neb import BulkGeometry
    from kmc.neb import balance_residual

    # Cubic corner-sharing PbI6, with layer normal along reciprocal b.
    s = System()
    cell = np.eye(3) * 6.0
    xyz = np.array([[0, 0, 0], [0.5, 0, 0], [0, 0.5, 0], [0, 0, 0.5]]) @ cell
    s.set_morph(*xyz.T, [0, 1, 1, 1], cell=cell)
    s.neighbor_species = np.array(["Pb", "I", "I", "I"])
    s.periodic = True
    s.time_units = "s"
    k = FigureKinetics("I", 300.0, BulkGeometry("I", (0, 1, 0), include_pairs=False))
    k.assign_to_system(s)
    apical = s.figure_hops["vacancy", 2]
    assert sum(hop.kind == "c3_AE" for _, _, hop in apical) == 8
    assert sum(hop.kind == "c4" for _, _, hop in apical) == 4
    assert balance_residual(s, "vacancy") < 1e-14
    assert balance_residual(s, "interstitial") < 1e-14


def test_sigma3_symmetry_preserves_periodic_edge_images():
    from pymatgen.core import Structure

    from kmc.gb_neb import Sigma3Catalogue

    structure = Structure(
        np.diag([6.0, 11.0, 13.0]), ["I", "I"], [[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]]
    )
    catalogue = Sigma3Catalogue("I", (edge(0, 1, "i3"),), (), symmetry_tolerance=0.001)
    edges, _ = catalogue._expand(structure, {0, 1})
    assert {(e.source, e.target, e.image[0]) for e in edges} == {
        (0, 1, -1),
        (0, 1, 0),
        (1, 0, 0),
        (1, 0, 1),
    }


def test_native_reaction_catalogues_match_python():
    from kmc.backend import native
    from kmc.events import ParticleEvents

    if native is None:
        pytest.skip("Compiled backend disabled or unavailable")

    edges = [edge(2, 1, "c1"), edge(1, 2, "c1")]
    for shift in (0, 1):
        edges.extend([edge(2, 3, "c1", shift), edge(3, 2, "c1", -shift)])
    k, s = model(edges, [PairRoute(0, 1, 2), PairRoute(3, 4, 5)], gb=[4])

    def check():
        assert k.rate(s) == sum(row[3] for row in k.available(s))
        for p in s.particles:
            expected = list(k.events(p, s))
            actual = native.figure_events(p, s, ParticleEvents)
            rates = np.asarray([row[0] for row in expected])
            assert actual.total == rates.sum()
            np.testing.assert_array_equal(actual.cumulative_rates, rates.cumsum())
            assert actual.destinations.tolist() == [row[1] for row in expected]
            assert actual.processes == tuple(row[2] for row in expected)

    from kmc.neb import create_pair, Frenkelpair2

    pair = create_pair(s, 0, 1, Frenkelpair2)
    check()
    blocker = Vacancy(2)
    s.set_particles([blocker])
    check()
    s.remove(blocker)
    _, dest, escape = next(k.events(pair, s))
    escape.action(pair, s, dest)
    check()
    vacancy, partner = s.particles
    blocker = Vacancy(3)
    s.set_particles([blocker])
    check()
    s.remove(blocker)
    _, dest, bind = list(k.events(vacancy, s))[-1]
    bind.action(vacancy, s, dest)
    check()
    s.reset_particles()
    s.set_particles([Vacancy(2)])
    check()
    s.set_material(1, 999)
    check()
