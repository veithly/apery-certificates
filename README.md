# Apéry certificates

A dependency-free Python implementation for computing and verifying Apéry sets
of numerical semigroups. Requires Python 3.10 or newer.

```python
from apery import largest_parity_gap, solve, verify

generators = [5, 7, 9]
certificate = solve(generators)
assert verify(generators, certificate)
print(certificate.distance)   # (0, 16, 7, 18, 9)
print(certificate.frobenius)   # 13
print(largest_parity_gap(certificate, 0))  # 8
```

Use `python -B -m unittest discover -s . -v` from this directory. The five
test groups cover Sylvester's formula, agreement with independent dynamic
programming, invalid certificates, boundary inputs and redundant generators.

## Guarantees and limits

Accepts a nonempty iterable of positive integers of greatest common divisor
one. Invalid inputs raise `ValueError`. The Frobenius number is the largest
nonnegative integer not generated as a nonnegative integer combination of
the input; for generators including 1, it is conventional to return −1.
The optional parity query returns `None` if no gap of that parity exists.

With smallest generator `m`, Dijkstra finds shortest paths on residues
modulo `m`. Each path costs the sum of its generators. For each nonzero
residue, the certificate stores a last generator: work backward along
those edges, decreasing the distance until residue zero. The independent
verifier checks these equalities, residue correctness and every shortest-path
triangle inequality. In a residue, all integers at or above its certified
lowest member are attained by adding copies of `m`; all lower ones are gaps.
For generators with the same residue, it suffices to check the smallest:
the others add nonnegative multiples of `m`.

Runtime and memory depend on the **value** of the smallest generator, not
just its bit length. With `m` residues and `k` distinct nonzero generator
residues, there are at most `mk` edges, computed on demand. Verification
uses `O(mk)` integer operations. No optimization or assumed bound makes
huge values of `m` cheap.
