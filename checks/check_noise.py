"""Exhaustive rational checks for direct and bridge noisy affine RR.

Every iterate is a 2x3 matrix acting on z=(x1,x2,1). All inequalities
are checked as 3x3 Loewner inequalities, hence simultaneously for all x0.
No external dependencies. Run with Python 3.10+ and assertions enabled.
"""

from fractions import Fraction as F
from itertools import permutations
from math import perm

I = ((1, 0), (0, 1))
A0 = ((1, 0, 0), (0, 1, 0))
O = ((0, 0, 0),) * 3
J = ((0, 0, 0), (0, 0, 0), (0, 0, 1))


def plus(x, y):
    return tuple(tuple(a + b for a, b in zip(r, s, strict=True)) for r, s in zip(x, y, strict=True))


def times(c, x):
    return tuple(tuple(c * a for a in r) for r in x)


def minus(x, y):
    return plus(x, times(-1, y))


def tr(x):
    return tuple(zip(*x, strict=True))


def mm(x, y):
    return tuple(tuple(sum(a * b for a, b in zip(r, s, strict=True)) for s in tr(y)) for r in x)


def gram(x, p=I):
    return mm(tr(x), mm(p, x))


def le(x, y):
    z = minus(y, x)
    (a, b, c), (d, e, f), (g, h, i) = z
    assert b == d and c == g and f == h
    assert (
        min(
            a,
            e,
            i,
            a * e - b * b,
            a * i - c * c,
            e * i - f * f,
            a * e * i + 2 * b * c * f - a * f * f - e * c * c - i * b * b,
        )
        >= 0
    ), z


def zero_matrix(m, n):
    return ((0,) * n,) * m


def coeff(b):
    return tuple((0, 0, x) for x in b)


def energy(x):
    return sum(a * a for r in x for a in r)


def sym(x):
    return times(F(1, 2), plus(x, tr(x)))


def evaluate(poly, w, deriv=False):
    out = O
    for m, term in enumerate(poly):
        if deriv and not m:
            continue
        out = plus(out, times(m * w ** (m - 1) if deriv else w**m, term))
    return out


def check(P, b, L, mu, eta, bridge):
    n = len(P)
    lam = eta * (2 - eta)
    xi = min(F(1), lam / eta**2)
    alpha = lam / max(F(1), eta) ** 2
    c = alpha / (12 * n)
    Q = [minus(I, times(eta, p)) for p in P]
    B = [coeff(x) for x in b]
    assert all(sum(col) == 0 for col in zip(*b, strict=True))
    sigma2 = sum(energy(v) for v in B) * F(1, n)
    Lbar = sum(L) * F(1, n)
    noise = (9 * eta**4 * n * Lbar / lam if bridge else 21 * eta**2 / xi) * sigma2
    p = F(0) if bridge else xi / (4 * n)
    assert 0 < alpha <= min(xi, lam) and alpha * lam <= 4 * eta**2
    if bridge:
        assert 24 * noise / alpha + eta**2 * n * Lbar * sigma2 <= (
            220 * eta**4 * n * Lbar * sigma2 / (alpha * lam)
        )
    assert c * mu <= F(1, 12)
    assert c * F(5, 2) + F(7, 6) * p <= xi / (2 * n)
    assert (24 if bridge else 12) * noise / alpha <= (
        (216 * eta**4 * n * Lbar / lam if bridge else 252 * eta**2 / xi) * sigma2 / alpha
    )
    w = [xi * F(n - k, 2 * n) for k in range(n + 1)]
    e = {(): A0}
    S = {(): zero_matrix(2, 3)}
    T = {}
    G = {}
    W, H, V, D, R, Y = [], [], [], [], [], []
    for k in range(n + 1):
        W.append([O] * (k + 1))
        H.append([O] * (k + 1))
        orders = list(permutations(range(n), k))
        for order in orders:
            if k:
                prev, i = order[:-1], order[-1]
                S[order] = plus(S[prev], B[i])
                e[order] = minus(mm(Q[i], e[prev]), times(eta, B[i]))
            T[order] = plus(e[order], times(eta, S[order])) if bridge else e[order]
            if k == n:
                assert S[order] == zero_matrix(2, 3) and T[order] == e[order]
        bias = zero_matrix(1, 3)
        coupled = zero_matrix(1, 3)
        variance = O
        pref = O
        cond = [0] * n
        for order in orders:
            left = set(range(n)) - set(order)

            def deleted(mask, order=order):
                return tuple(a for j, a in enumerate(order) if not mask >> j & 1)

            # Compute the Mobius differences by deletion, not the recurrence.
            ds = [T[deleted(mask)] for mask in range(1 << k)]
            for j in range(k):
                for mask in range(1 << k):
                    if mask >> j & 1:
                        ds[mask] = minus(ds[mask ^ (1 << j)], ds[mask])
            G[order] = ds
            for mask, delta in enumerate(ds):
                m = mask.bit_count()
                W[k][m] = plus(W[k][m], gram(delta))
                for i in left:
                    H[k][m] = plus(H[k][m], gram(delta, P[i]))
            for i in left:
                cond[i] += energy(S[order])
                bias = plus(bias, mm((b[i],), e[order]))
                if bridge:
                    v = gram(S[order], P[i])
                    for j in order:
                        v = plus(v, times(w[k], gram(B[j], P[i])))
                    variance = plus(variance, v)
                for j, a in enumerate(order):
                    # Starting from order, replace seen a by fresh i.
                    alt = order[:j] + (i,) + order[j + 1 :]
                    diff = minus(e[alt], e[order])
                    coupled = plus(coupled, mm((b[a],), diff))
                    if not bridge:
                        assert diff == minus(minus(T[alt], T[deleted(1 << j)]), ds[1 << j])
            if k:
                # Check the exact affine update of each mixed difference.
                prev, i = order[:-1], order[-1]
                for mask, delta in enumerate(G[prev]):
                    extra = zero_matrix(2, 3)
                    if bridge:
                        if mask == 0:
                            extra = times(eta**2, mm(P[i], S[prev]))
                        elif mask.bit_count() == 1:
                            extra = times(eta**2, mm(P[i], B[prev[mask.bit_length() - 1]]))
                    elif mask == 0:
                        extra = times(-eta, B[i])
                    new = plus(mm(Q[i], delta), extra)
                    assert ds[mask] == new
                    assert ds[mask + (1 << (k - 1))] == minus(new, delta)
            avgP = zero_matrix(2, 2)
            for component in P:
                avgP = plus(avgP, times(F(1, n), component))
            pref = plus(pref, gram(e[order], avgP))
        den = perm(n, k)
        W[k] = [times(F(1, den), x) for x in W[k]]
        V.append(evaluate(W[k], w[k]))
        D.append(evaluate(W[k], w[k], True))
        if k < n:
            assert eta * (1 + w[k]) <= 2 and eta**2 * w[k] <= lam / 2
            if n >= 2:
                assert c * (n + k + 2) <= lam / 4
            factor = F(1, perm(n, k + 1))
            H[k] = [times(factor, x) for x in H[k]]
            bias = times(factor, bias)
            assert bias == times(factor / n, coupled)
            assert all(v * F(1, perm(n - 1, k)) <= n * sigma2 for v in cond)
            if bridge:
                le(times(factor, variance), times((1 + w[k]) * n * Lbar * sigma2, J))
            else:
                q = F(k, n)
                assert 16 * q / xi + 4 * (1 + w[k]) ** 2 * eta**2 / lam + 1 + w[k] <= 21 / xi
                le(mm(tr(bias), bias), times(F(4 * k, n * n) * sigma2, D[k]))
                for sign in (-1, 1):
                    le(
                        times(sign * 2 * eta, sym(((0, 0, 0), (0, 0, 0), bias[0]))),
                        plus(times(p, D[k]), times(16 * q * eta**2 * sigma2 / xi, J)),
                    )
        corr = times(2 + w[k], D[k])
        if k:
            corr = plus(corr, times(2 * k, evaluate(H[k - 1], w[k])))
        R.append(corr)
        Y.append(plus(plus(V[k], times(c, corr)), times(F(7, 6) * p, D[k])))
        h = times(n - k, evaluate(H[k], w[k]))
        le(times(mu, V[k]), plus(h, R[k]))
        if bridge:
            le(
                times(F(1, den), pref),
                plus(times(F(2, n), plus(h, R[k])), times(2 * eta**2 * n * Lbar * sigma2, J)),
            )
        else:
            le(times(F(1, den), pref), times(F(1, n), plus(h, R[k])))
        if k:
            hk = evaluate(H[k - 1], w[k - 1])
            rhs = plus(times(lam / 4, hk), times(xi / (2 * n), D[k]))
            rhs = minus(rhs, times(p, D[k - 1]))
            le(rhs, plus(minus(V[k - 1], V[k]), times(noise, J)))
            target = times(c, plus(times(n - k + 1, hk), R[k - 1]))
            target = plus(target, times(p / 6, D[k - 1]))
            le(target, plus(minus(Y[k - 1], Y[k]), times(noise, J)))
            le(Y[k], plus(times(1 / (1 + c * mu), Y[k - 1]), times(noise, J)))
            upper = plus(V[k - 1], times(p, D[k - 1]))
            le(Y[k], plus(upper, times(noise, J)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    E = ((1, 0), (0, 0))
    G = ((0, 0), (0, 1))
    P = times(F(1, 25), ((9, 12), (12, 16)))
    Q = minus(I, P)
    cases = [
        ([I], [(0, 0)], [1], 1),
        ([E, P], [(2, 1), (-2, -1)], [1, 1], F(2, 5)),
        ([E, G, P, Q], [(-3, 0), (0, -4), (3, 4), (0, 0)], [1] * 4, 2),
        ([E, G, P, Q, E], [(1, -1), (3, 0), (1, 4), (-2, -1), (-3, -2)], [1] * 5, 2),
        (
            [E, G, times(F(1, 4), I), times(F(1, 2), P)],
            [(1, 0), (0, -1), (8, -14), (-9, 15)],
            [1, 1, F(1, 4), F(1, 2)],
            F(5, 4),
        ),
    ]
    for ps, b, ls, mu in cases:
        for eta in (F(1, 20), F(1, 2), F(1), F(3, 2), F(199, 100)):
            for bridge in (False, True):
                check(ps, b, ls, mu, eta, bridge)
            print(f"n={len(ps)}, eta={eta}, mu={mu}: direct and bridge PASS")
