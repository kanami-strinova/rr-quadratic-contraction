"""Exact Loewner-order checks for the deletion-potential proof.

2x2 rational data. Delta_B is computed by inclusion-exclusion over deletions
from every ordered prefix, independently of the proposed recurrences.
No external dependencies. Run with Python 3.10+ and assertions enabled.
"""

from fractions import Fraction as F
from itertools import permutations
from math import comb, perm

O = (0, 0, 0, 0)
I = (1, 0, 0, 1)
E = (1, 0, 0, 0)
G = (0, 0, 0, 1)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y, strict=True))


def scale(c, x):
    return tuple(c * a for a in x)


def sub(x, y):
    return add(x, scale(-1, y))


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h)


def gram(x, p=I):
    a, b, c, d = x
    return mul((a, c, b, d), mul(p, x))


def le(x, y):
    a, b, c, d = sub(y, x)
    assert b == c and a >= 0 and d >= 0 and a * d >= b * b, (x, y)


def poly(coeffs, w, derivative=False):
    z = O
    for m, x in enumerate(coeffs):
        if derivative and not m:
            continue
        f = m * w ** (m - 1) if derivative else w**m
        z = add(z, scale(f, x))
    return z


def audit(P, eta, mu):
    n = len(P)
    lam = eta * (2 - eta)
    assert 0 < lam <= 1
    total = O
    for p in P:
        le(O, p)
        le(p, I)
        total = add(total, p)
    le(scale(mu, I), total)
    exact = all(mul(p, p) == p for p in P)
    Q = [sub(I, scale(eta, p)) for p in P]
    W, H = [], []
    products = {(): I}
    for k in range(n + 1):
        W.append([O] * (k + 1))
        H.append([O] * (k + 1))
        for order in permutations(range(n), k):
            if k:
                products[order] = mul(Q[order[-1]], products[order[:-1]])
            ds = [
                products[tuple(a for j, a in enumerate(order) if not b >> j & 1)]
                for b in range(1 << k)
            ]
            for j in range(k):
                for b in range(1 << k):
                    if b >> j & 1:
                        ds[b] = sub(ds[b ^ (1 << j)], ds[b])
            for b, d in enumerate(ds):
                m = b.bit_count()
                W[k][m] = add(W[k][m], gram(d))
                for j in set(range(n)) - set(order):
                    H[k][m] = add(H[k][m], gram(d, P[j]))
        W[k] = [scale(F(1, perm(n, k)), x) for x in W[k]]
        if k < n:
            H[k] = [scale(F(1, perm(n, k + 1)), x) for x in H[k]]
    for k in range(n):
        for m in range(k + 2):
            rhs = sub(W[k][m], scale(lam, H[k][m])) if m <= k else O
            if m:
                rhs = add(rhs, scale(eta**2, H[k][m - 1]))
            le(W[k + 1][m], rhs)
            if exact:
                assert W[k + 1][m] == rhs
    # Binomial interpolation over the random arrival count. Check the
    # time derivative AND the total derivative along the moving weight.
    # Use a rational lower approximation to 3 - 2*sqrt(2) when eta>1.
    a = F(3, 10) if eta <= 1 else F(17, 100)
    assert (1 - a) ** 2 * (1 - a * lam) >= a * eta**2
    for s in [F(j, 4) for j in range(5)]:
        beta = (1 - a) * lam / eta**2
        u = beta * (1 - s)
        value, deriv, clock, hazard = O, O, O, O
        for j in range(n + 1):
            pr = comb(n, j) * s**j * (1 - s) ** (n - j)
            value = add(value, scale(pr, poly(W[j], u)))
            deriv = add(deriv, scale(pr, poly(W[j], u, True)))
            if j < n:
                q = n * comb(n - 1, j) * s**j * (1 - s) ** (n - 1 - j)
                clock = add(clock, scale(q, sub(poly(W[j + 1], u), poly(W[j], u))))
                hazard = add(hazard, scale(q, poly(H[j], u)))
        le(clock, scale(eta**2 * u - lam, hazard))
        if exact:
            assert clock == scale(eta**2 * u - lam, hazard)
        le(sub(clock, scale(beta, deriv)), scale(-a * lam * mu, value))
    # Check the one-step potential in Loewner order for every prefix.
    for r, c, beta in [(4, lam / (9 * n), lam / 6)] + (
        [(2, lam / (5 * n), lam / 2)] if eta <= 1 else []
    ):
        if n == 1:
            le(W[1][0], scale(1 / (1 + c * mu), I))
            continue
        w = [beta * (n - k) / n for k in range(n + 1)]
        V = [poly(W[k], w[k]) for k in range(n + 1)]
        R, Y = [], []
        for k in range(n + 1):
            correction = scale(F(r, r - 1) + w[k], poly(W[k], w[k], True))
            if k:
                correction = add(correction, scale(r * k, poly(H[k - 1], w[k])))
            R.append(correction)
            Y.append(add(V[k], scale(c, R[k])))
            h = scale(n - k, poly(H[k], w[k]))
            le(scale(mu, V[k]), add(h, R[k]))
            le(
                scale(
                    F(1, perm(n, k)),
                    sum_matrices(gram(products[z], total) for z in permutations(range(n), k)),
                ),
                add(h, R[k]),
            )
            le(W[k][0], V[k])
            le(V[k], Y[k])
            le(Y[k], scale((1 + c * mu) ** (-k), I))
            if k:
                h0 = scale(n - k + 1, poly(H[k - 1], w[k - 1]))
                le(scale(c, add(h0, R[k])), sub(V[k - 1], V[k]))
                le(scale(1 + c * mu, Y[k]), Y[k - 1])
    return n, eta, mu, exact


def sum_matrices(terms):
    result = O
    for term in terms:
        result = add(result, term)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    P = scale(F(1, 25), (9, 12, 12, 16))
    T = sub(I, P)
    cases = [
        ([I], 1),
        ([E, P], F(2, 5)),
        ([E, G, P, T], 2),
        ([E, G, P, T, E], 2),
        ([E, G, scale(F(1, 2), P), add(T, scale(F(1, 2), P)), scale(F(1, 3), I)], F(7, 3)),
    ]
    for rows, mu in cases:
        for step in (F(1, 10), F(1), F(19, 10), F(199, 100)):
            n, eta, mu, exact = audit(rows, step, mu)
            print(f"n={n}, eta={eta}, mu={mu}, projections={exact}: PASS")
