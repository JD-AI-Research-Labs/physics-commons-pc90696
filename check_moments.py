"""Finite exact operator checks for §1 and the Fourier convention of §3."""

from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def add(x, y, sign=1):
    return tuple(a+sign*b for a, b in zip(x, y))


def shift(momentum, index, q):
    out = list(momentum)
    out[index] = add(out[index], q)
    return tuple(out)


def compose(left, right, state):
    for w, c in right(state):
        for v, d in left(w):
            yield v, c*d


def commutator(left, right):
    def action(state):
        yield from compose(left, right, state)
        for v, c in compose(right, left, state):
            yield v, -c

    @lru_cache(maxsize=16384)
    def reduced(state):
        return tuple(collect(action(state)).items())

    return reduced


def collect(terms):
    out = defaultdict(int)
    for v, c in terms:
        out[v] += c
    return {v: c for v, c in out.items() if c}


# Torus side 2*pi, lambda/V=1. Arbitrary anisotropic finite even potential.
weights = {(0, 0, 0): 18}
for q, c in [((1, 0, 0), 2), ((0, 1, 0), 3), ((1, 2, -1), 1)]:
    weights[q] = weights[tuple(-x for x in q)] = c


def hamiltonian(state):
    yield state, Fraction(sum(dot(p, p) for p in state), 2)
    for i, j in combinations(range(len(state)), 2):
        for q, c in weights.items():
            yield shift(shift(state, i, q), j, tuple(-x for x in q)), c


def density(k):
    def action(state):
        for j in range(len(state)):
            yield shift(state, j, k), 1
    return action


def third(state, k):
    t = Fraction(dot(k, k), 2)
    yield state, 2*len(state)*t**3+6*t*sum(dot(p, k)**2 for p in state)

    def g(q):
        return dot(k, q)**2 * weights.get(q, 0)

    support = {add(q, k, sign) for q in weights for sign in (-1, 0, 1)}
    for i, j in combinations(range(len(state)), 2):
        for q in support:
            yield shift(shift(state, i, q), j, tuple(-x for x in q)), (
                g(add(q, k))+g(add(q, k, -1))-2*g(q))


def check():
    count = 0
    for k in [(1, 0, 0), (0, 1, 0), (1, -2, 1)]:
        plus, minus = density(k), density(tuple(-x for x in k))
        a = commutator(hamiltonian, plus)
        adjoint = commutator(minus, hamiltonian)
        first = commutator(minus, a)
        cubic = commutator(adjoint, commutator(hamiltonian, a))
        for n in (2, 3):
            for state in product([(0, 0, 0), (1, -2, 3)], repeat=n):
                if collect(first(state)) != {state: n*dot(k, k)}:
                    raise ArithmeticError("first moment")
                if collect(cubic(state)) != collect(third(state, k)):
                    raise ArithmeticError("third moment")
                count += 1
    print("Exact first and third double commutator checks on momentum vectors:", count)


if __name__ == "__main__":
    check()
