"""Compiled inner loops for the direct KMC method. Keep bounds checks enabled."""
from libc.math cimport isfinite
from libc.stdint cimport int32_t

import numpy as np


def check_rates(const double[:] rates, process):
    cdef double value
    cdef Py_ssize_t i
    for i in range(rates.shape[0]):
        value = rates[i]
        if not isfinite(value):
            raise ValueError(f"Non-finite rate produced by {process!r}.")
        if value < 0:
            raise ValueError(f"Negative rate produced by {process!r}.")


def affected_particles(system, changed_sites, dirty):
    """Gather occupied origins directly, without allocating per-site tuples."""
    cdef list occupants = system._particles_at_site
    cdef Py_ssize_t site
    for site in system.affected_origins(changed_sites):
        if occupants[site]:
            dirty.update(occupants[site])


def generation_rate(const int32_t[:, :] endpoints, list rates,
                    const int32_t[:] mats, const int32_t[:] occupancy):
    cdef Py_ssize_t i, a, b
    cdef list available = []
    for i in range(endpoints.shape[0]):
        a, b = endpoints[i, 0], endpoints[i, 1]
        if mats[a] != 999 and mats[b] != 999 and not occupancy[a] and not occupancy[b]:
            available.append(rates[i])
    # Match the running Python version’s float summation algorithm.
    return sum(available)


def figure_events(particle, system, catalogue):
    """Mirror FigureKinetics.events for a single built-in process.

    Read live counts on every refresh. Keep periodic images as distinct entries
    and preserve the original hop-then-reaction order and NumPy reduction.
    """
    cdef Py_ssize_t source = particle.position
    cdef Py_ssize_t dest, site, bound, n = 0
    cdef const int32_t[:] mats = system.mats
    cdef const int32_t[:] occupancy = system.site_occupancy
    species = particle.species
    key = (species, source)
    ghost = getattr(particle, "ghost_site", None)
    hops = system.figure_hops.get(key, ())
    pairs = system.figure_pairs.get((*key, ghost), ())
    if not hops and not pairs:
        return catalogue.empty()

    counterpart = "interstitial" if species == "vacancy" else "vacancy"
    counts = system._species_site_counts.get(counterpart)
    cdef const int32_t[:] partners = counts
    cdef Py_ssize_t size = len(hops) + len(pairs)
    rates = np.empty(size, dtype=float)
    targets = np.empty(size, dtype=np.int32)
    cdef double[:] values = rates
    cdef int32_t[:] destinations = targets
    cdef list labels = []
    cdef double rate
    cdef bint blocked
    contacts = system.figure_contacts
    for rate, dest, hop in hops:
        if mats[dest] == 999 or (dest != source and occupancy[dest]):
            continue
        if counts is not None:
            blocked = False
            for site in contacts.get((species, dest), ()):
                if partners[site]:
                    blocked = True
                    break
            if blocked:
                continue
        values[n], destinations[n] = rate, dest
        labels.append(hop)
        n += 1

    for rate, dest, action in pairs:
        bound = action.route.bound
        if action.kind == "bind0":
            # bind0 is registered only on vacancies.
            if (occupancy[dest] != 1 or counts is None or not partners[dest]
                    or mats[bound] == 999 or occupancy[bound]):
                continue
        elif bound != ghost or (action.kind != "heal" and
                               (mats[dest] == 999 or occupancy[dest])):
            continue
        values[n], destinations[n] = rate, dest
        labels.append(action)
        n += 1

    check_rates(values[:n], species)
    total = float(rates[:n].sum())
    cumulative = rates[:n]
    cumulative.cumsum(out=cumulative)
    return catalogue(cumulative, tuple(labels), targets[:n], total)


def tree_set(double[:] values, double[:] tree, Py_ssize_t index, double value):
    """Update one leaf and its ancestors. Return the change in total rate."""
    if index < 0 or index >= values.shape[0]:
        raise IndexError("Invalid Fenwick tree index.")
    if not isfinite(value) or value < 0:
        raise ValueError("KMC propensities must be finite and non-negative.")
    cdef double delta = value - values[index]
    if delta:
        values[index] = value
        index += 1
        while index < tree.shape[0]:
            tree[index] += delta
            index += index & -index
    return delta


def tree_find(const double[:] tree, double target, Py_ssize_t bit):
    """Binary lifting with the same half-open intervals as FenwickTree.find."""
    cdef Py_ssize_t index = 0, candidate
    cdef double accumulated = 0.
    while bit > 0:
        candidate = index + bit
        if candidate < tree.shape[0] and accumulated + tree[candidate] <= target:
            index = candidate
            accumulated += tree[candidate]
        bit >>= 1
    return index
