"""Exact Apéry-set certificates for finitely generated numerical semigroups."""

from dataclasses import dataclass
from heapq import heappop, heappush
from math import gcd
from collections.abc import Iterable


def _generators(values: Iterable[int]) -> tuple[int, ...]:
    values = tuple(values)
    if not values or any(type(x) is not int or x <= 0 for x in values):
        raise ValueError("a nonempty iterable of positive integers is required")
    gs = tuple(sorted(set(values)))
    if gcd(*gs) != 1:
        raise ValueError("generator gcd is not one; there is no largest gap")
    return gs


def _step_choices(gs: tuple[int, ...]) -> tuple[int, ...]:
    """Keep the least generator of each nonzero residue; others add copies of m."""
    m = gs[0]
    steps: dict[int, int] = {}
    for g in gs:
        if g % m:
            steps.setdefault(g % m, g)
    return tuple(steps.values())


@dataclass(frozen=True)
class AperyCertificate:
    """distance[r] is a candidate least representable number of residue r.

    For r != 0, last_generator[r] encodes a strictly decreasing
    path back to residue 0, so every stated distance is representable.
    """
    distance: tuple[int, ...]
    last_generator: tuple[int, ...]

    @property
    def frobenius(self) -> int:
        # Multiplicity 1 has no gaps; use integer convention F = -1.
        return max(self.distance) - len(self.distance)


def solve(generators: Iterable[int]) -> AperyCertificate:
    """Dijkstra in a graph of residues modulo the smallest generator."""
    gs = _generators(generators)
    m = gs[0]
    steps = _step_choices(gs)
    distance: list[int | None] = [None] * m
    via = [0] * m
    distance[0] = 0
    heap = [(0, 0)]
    while heap:
        x, r = heappop(heap)
        if distance[r] != x:
            continue
        for g in steps:
            s = (r + g) % m
            y = x + g
            if distance[s] is None or y < distance[s]:
                distance[s], via[s] = y, g
                heappush(heap, (y, s))
    assert all(d is not None for d in distance)
    return AperyCertificate(tuple(d for d in distance if d is not None), tuple(via))


def verify(generators: Iterable[int], cert: AperyCertificate) -> bool:
    """Verify the certificate without running Dijkstra.

    Last-edge equalities (each generator positive) give attainable
    representatives. Triangle inequalities from residue 0 give a lower
    bound on all attainable costs, including any longer representation.
    """
    gs = _generators(generators)
    m = gs[0]
    d, via = cert.distance, cert.last_generator
    if len(d) != m or len(via) != m or d[0] != 0 or via[0] != 0:
        return False
    if any(type(x) is not int or x < 0 or x % m != r for r, x in enumerate(d)):
        return False
    if any(type(g) is not int for g in via):
        return False
    admissible = frozenset(gs)
    for r in range(1, m):
        g = via[r]
        if g not in admissible or d[r] != d[(r - g) % m] + g:
            return False
    steps = _step_choices(gs)
    return all(d[(r + g) % m] <= x + g for r, x in enumerate(d) for g in steps)


def largest_parity_gap(cert: AperyCertificate, parity: int) -> int | None:
    """Largest nonnegative gap of the selected parity, or None."""
    if parity not in (0, 1):
        raise ValueError("parity must be zero or one")
    m = len(cert.distance)
    biggest = -1
    for d in cert.distance:
        x = d - m
        if x % 2 != parity:
            if m % 2 == 0:
                continue
            x -= m
        biggest = max(biggest, x)
    return biggest if biggest >= 0 else None
