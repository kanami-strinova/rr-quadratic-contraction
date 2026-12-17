"""Exact finite checks for contraction by a random permutation of projections.

Run with Python 3.10+ and assertions enabled. No third-party modules are used.
All examples are real. The checks complement the proof and do not certify
the asymptotic statements or the concentration estimate.
"""

from fractions import Fraction as F
from itertools import permutations
from math import factorial


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def norm2(x):
    return dot(x, x)


def difference(x, y):
    return tuple(a - b for a, b in zip(x, y, strict=True))


def identity(d):
    return tuple(tuple(int(i == j) for j in range(d)) for i in range(d))


def transpose(A):
    return tuple(zip(*A, strict=True))


def apply(A, x):
    return tuple(dot(row, x) for row in A)


def multiply(A, B):
    columns = transpose(B)
    return tuple(tuple(dot(row, col) for col in columns) for row in A)


def linear(*terms):
    """A linear combination given pairs (coefficient, matrix)."""
    d = len(terms[0][1])
    return tuple(
        tuple(sum(c * A[i][j] for c, A in terms) for j in range(d)) for i in range(d)
    )


def psd(A):
    """Check positive semidefiniteness by exact Schur complements."""
    assert A == transpose(A)
    while A:
        pivot, *v = A[0]
        assert pivot >= 0
        if not pivot:
            assert not any(v)
            A = tuple(row[1:] for row in A[1:])
        else:
            A = tuple(
                tuple(z - F(x * y, pivot) for z, y in zip(row[1:], v, strict=True))
                for row, x in zip(A[1:], v, strict=True)
            )


def projector(u):
    return tuple(tuple(F(a * b, norm2(u)) for b in u) for a in u)


def tensor_square(Q):
    return tuple(tuple(a * b for a in x for b in y) for x in Q for y in Q)


def flatten(A):
    return tuple(x for row in A for x in row)


def mean(values, size):
    return tuple(F(sum(col), size) for col in zip(*values, strict=True))


def audit(rows, gap, lift):
    """Compute every conditional mean by enumerating the actual products."""
    n, d = len(rows), len(rows[0])
    I = identity(d)
    P = [projector(row) for row in rows]
    Q = [linear((1, I), (-1, p)) for p in P]
    gap = F(gap)
    total = linear(*[(1, p) for p in P])
    psd(linear((1, total), (-gap, I)))
    if lift:
        assert total == linear((gap, I)) and gap == F(n, d)
    R = [tensor_square(q) for q in Q] if lift else Q
    x = flatten(I) if lift else tuple(range(1, d + 1))
    J = identity(len(x))
    for op in R:
        assert op == transpose(op) == multiply(op, op)
    psd(linear((n - gap, J), *[(-1, op) for op in R]))

    g = []
    trace_sum = 0
    for S in range(1 << n):
        labels = [i for i in range(n) if S >> i & 1]
        values = []
        for order in permutations(labels):
            T = I
            for i in order:
                T = multiply(Q[i], T)
            if lift:
                values.append(flatten(multiply(T, transpose(T))))
                if len(labels) == n:
                    trace_sum += norm2(flatten(T))
            else:
                values.append(apply(T, x))
        assert len(values) == factorial(len(labels))
        g.append(mean(values, len(values)))
        if labels:
            last = [apply(R[i], g[S ^ (1 << i)]) for i in labels]
            assert g[S] == mean(last, len(labels))
    assert g[0] == x

    # Test the derivative as a polynomial of degree <= n - 1. More than n
    # distinct rational evaluations verify the identity for these fixtures.
    energies = [norm2(v) for v in g]
    edges = []
    for S, a in enumerate(g):
        for i, op in enumerate(R):
            if S >> i & 1:
                continue
            b = g[S | (1 << i)]
            Ra, Rb = apply(op, a), apply(op, b)
            loss_a = norm2(difference(a, Ra))
            loss_b = norm2(difference(b, Rb))
            residual = difference(b, Ra)
            edges.append(
                (S.bit_count(), loss_a, loss_b, norm2(residual), dot(b, residual))
            )
    for j in range(1, n + 2):
        t = F(j, n + 2)
        mass = G = derivative = 0
        for S, value in enumerate(energies):
            k = S.bit_count()
            prob = t**k * (1 - t) ** (n - k)
            mass += prob
            G += prob * value
            derivative += prob * value * (k / t - (n - k) / (1 - t))
        assert mass == 1
        mass = cancel = exact = weighted = curvature = 0
        for k, left, right, residual, cross in edges:
            prob = t**k * (1 - t) ** (n - 1 - k)
            mass += prob
            cancel += prob * cross
            exact += prob * (left + residual)
            weighted += prob * (left + right)
            curvature += prob * ((1 - t) * left + t * right)
        assert mass == n and cancel == 0 and -derivative == exact
        assert exact >= weighted >= curvature / max(t, 1 - t)
        assert curvature >= gap * G

    p, q = gap.numerator, gap.denominator
    assert energies[-1] ** q * 4**p <= energies[0] ** q
    if lift:
        expected_trace = F(trace_sum, factorial(n))
        assert expected_trace == dot(x, g[-1])
        assert expected_trace**2 <= d * energies[-1]
        assert expected_trace**d * 2**n <= d**d
    print(f"d={d}, n={n}, gap={gap}, lifted={lift}, permutations={factorial(n)} PASS")


def check_local_bound():
    """Test noncommuting, nearly extremal rational inputs to the local bound."""
    I = identity(2)
    for a in (F(1, 8), F(1, 64), F(1, 1024)):
        h = a / 4
        L = ((2 + h, 0), (0, 1 + h))
        B = linear((2 - h, projector((1, h))))
        assert multiply(L, B) != multiply(B, L)
        psd(B)
        psd(linear((1, L), (-1, B)))
        psd(linear((1, L), (-1, I)))
        error = multiply(linear((1, L), (-2, I)), B)
        psd(linear((a * a, I), (-1, multiply(transpose(error), error))))
        psd(linear((1, L), (3 * a - 1, I), (-F(1, 2), B)))
    print("Local matrix estimate, 3 noncommuting examples PASS")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    audit([(1, 0), (3, 4)], F(2, 5), False)
    audit([(1, 0), (0, 1), (3, 4), (-4, 3)], 2, False)
    audit([(1,), (1,)], 2, True)
    audit([(1, 0), (0, 1), (3, 4), (-4, 3), (1, 0), (0, 1)], 3, True)
    audit([(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)], F(4, 3), True)
    check_local_bound()
