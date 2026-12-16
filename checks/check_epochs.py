"""Exhaust two independent epochs with exact arithmetic (standard library only).

Each iterate is a 2 x 3 matrix acting on (x0, y0, noise_scale). The leading
2 x 2 block of an expected quadratic form tests the noiseless claim for all
initial errors. The full form also tests every scaling of the given noise.
"""

from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations, product
from math import isqrt, lcm

# Symmetric matrices are stored by upper triangle, in row order.
TRIANGLE = tuple(combinations_with_replacement(range(3), 2))
IDENTITY = (1, 0, 1)


def spectrum(matrix):
    """All examples have rational eigenvalues, checked here."""
    a, b, c = matrix
    disc = F((a - c) ** 2 + 4 * b * b)
    root = F(isqrt(disc.numerator), isqrt(disc.denominator))
    if root * root != disc:
        raise ValueError("Expected rational eigenvalues")
    return (a + c - root) / 2, (a + c + root) / 2


def integer_rows(rows):
    scale = lcm(*(x.denominator for row in rows for x in row))
    return scale, [tuple(int(scale * x) for x in row) for row in rows]


def add_form(total, matrix, rows):
    """Accumulate rows^T matrix rows without any rounding."""
    a, b, c = matrix
    x, y = rows
    for k, (i, j) in enumerate(TRIANGLE):
        total[k] += a * x[i] * x[j] + b * (x[i] * y[j] + y[i] * x[j]) + c * y[i] * y[j]


def expectations(hessians, gradients, eta, projector, curvature):
    """Return expected squared distances and objective gaps at T = 1,...,2n."""
    n = len(hessians)
    updates = [
        (1 - eta * a, -eta * b, 1 - eta * c, -eta * u, -eta * v)
        for (a, b, c), (u, v) in zip(hessians, gradients, strict=True)
    ]
    scale, updates = integer_rows(updates)
    weight, (proj, S) = integer_rows([projector, curvature])
    powers = [scale**j for j in range(2 * n + 1)]
    distances = [[0] * 6 for _ in powers]
    losses = [[0] * 6 for _ in powers]
    orders = list(permutations(range(n)))
    for first, second in product(orders, repeat=2):
        rows = ((1, 0, 0), (0, 1, 0))
        sums = [((0, 0, 0), (0, 0, 0))]
        for t, i in enumerate(first + second, 1):
            # At time t, both the error and sum of earlier errors are
            # represented by integer matrices with denominator scale**t.
            sums.append(
                tuple(
                    tuple(scale * (p + q) for p, q in zip(s, r, strict=True))
                    for s, r in zip(sums[-1], rows, strict=True)
                )
            )
            h = t // 2
            suffix = tuple(
                tuple(p - powers[t - h] * q for p, q in zip(s, r, strict=True))
                for s, r in zip(sums[t], sums[h], strict=True)
            )
            add_form(losses[t], S, suffix)

            a, b, c, u, v = updates[i]
            x, y = rows
            z = (0, 0, powers[t - 1])
            rows = (
                tuple(a * p + b * q + u * r for p, q, r in zip(x, y, z, strict=True)),
                tuple(b * p + c * q + v * r for p, q, r in zip(x, y, z, strict=True)),
            )
            add_form(distances[t], proj, rows)

    for t in range(1, 2 * n + 1):
        denom = len(orders) ** 2 * powers[t] ** 2 * weight
        loss_denom = denom * 2 * n * (t - t // 2) ** 2
        yield (
            t,
            tuple(F(x, denom) for x in distances[t]),
            tuple(F(x, loss_denom) for x in losses[t]),
        )


def check_form(label, form, projector, initial, noise=None):
    """Check every principal minor of the difference of the two forms."""
    p, q, r = projector
    upper = (initial * p, initial * q, 0, initial * r, 0, noise or 0)
    a, b, c, d, e, f = (x - y for x, y in zip(upper, form, strict=True))
    minors = [a, d, a * d - b * b]
    if noise is not None:
        minors += [
            f,
            a * f - c * c,
            d * f - e * e,
            a * d * f + 2 * b * c * e - a * e * e - d * c * c - f * b * b,
        ]
    if min(minors) < 0:
        raise AssertionError(f"{label}: negative principal minor {min(minors)}")


def check_case(name, hessians, gradients, eta):
    n = len(hessians)
    if len(gradients) != n or any(map(sum, zip(*gradients, strict=True))):
        raise ValueError("Expected n gradients summing to zero")
    bounds = [spectrum(P) for P in hessians]
    if any(lo < 0 or hi > 1 for lo, hi in bounds):
        raise ValueError("Each Hessian must lie between zero and I")
    nL = sum(hi for lo, hi in bounds)
    S = tuple(map(sum, zip(*hessians, strict=True)))
    lo, hi = spectrum(S)
    mu = lo or hi
    # For rank one, S / hi projects onto the common kernel's complement.
    proj = IDENTITY if lo else tuple(x / hi for x in S)
    p, q, r = proj
    variance = sum((p * u * u + 2 * q * u * v + r * v * v for u, v in gradients), F(0)) / n
    lam = eta * (2 - eta)
    L = 5 if eta <= 1 else 9
    prefix = 1 / (1 + lam * mu / (L * n))
    # 43/250 > 3 - 2 sqrt(2), since (3 - 43/250)^2 < 8.
    # For z >= 0 with z/64 < 1, (1-z/64)^64 <= exp(-z).
    a_upper = F(3, 10) if eta <= 1 else F(43, 250)
    epoch = (1 - a_upper * lam * mu / 64) ** 64

    xi = min(1, lam / eta**2)
    alpha = lam / max(1, eta) ** 2
    rho = 1 / (1 + alpha * mu / (12 * n))
    direct = 21 * eta**2 / xi
    boundary = 9 * eta**4 * nL / lam
    noise = min(252 * eta**2 / (xi * alpha), 220 * eta**4 * nL / (alpha * lam))
    if eta <= 1 and noise > 252 * min(eta, nL * eta**2):
        raise AssertionError("Simplified noise coefficient failed")

    for t, distance, loss in expectations(hessians, gradients, eta, proj, S):
        label = f"{name}, eta={eta}, T={t}"
        h = t // 2
        check_form(label + " prefix", distance, proj, prefix**t)
        if t % n == 0:
            check_form(label + " epoch", distance, proj, epoch ** (t // n))
        check_form(label + " Corollary 2", loss, proj, L * prefix**h / (2 * lam * (t - h)))
        check_form(
            label + " Theorem 3", loss, proj, 12 * rho**h / (alpha * (t - h)), variance * noise
        )
        accumulated = variance * (1 - rho**t) / (1 - rho)
        check_form(label + " direct", distance, proj, rho**t, accumulated * direct)
        if t % n == 0:
            check_form(
                label + " boundary", distance, proj, rho**t, accumulated * min(direct, boundary)
            )


def main():
    plus = (F(9, 25), F(12, 25), F(16, 25))
    minus = (F(9, 25), -F(12, 25), F(16, 25))
    cases = [
        ("singleton", [(1, 0, F(1, 2))], [(0, 0)]),
        ("noncommuting", [(1, 0, F(1, 3)), (F(43, 75), F(8, 25), F(19, 25))], [(2, -1), (-2, 1)]),
        ("isotropic sum", [(F(14, 25), 0, 0), plus, minus], [(-6, 0), (3, 4), (3, -4)]),
        (
            "four labels",
            [(1, 0, 0), plus, minus, (0, 0, F(1, 2))],
            [(-3, 0), (6, 8), (-3, 4), (0, -12)],
        ),
        # n times the mean smoothness is one, so the compensated noise
        # term wins even above unit step. The last label is a no-op.
        (
            "low curvature",
            [(F(1, 2), 0, 0), tuple(x / 4 for x in plus), tuple(x / 4 for x in minus), (0, 0, 0)],
            [(-6, 0), (3, 4), (3, -4), (0, 0)],
        ),
        # Both initial error and gradient noise can have kernel components.
        ("common kernel", [plus, plus, tuple(x / 2 for x in plus)], [(3, 1), (-1, 5), (-2, -6)]),
    ]
    steps = [F(1, 16), F(1, 3), F(1), F(1001, 1000), F(3, 2), F(199, 100)]
    for name, hessians, gradients in cases:
        for eta in steps:
            check_case(name, hessians, gradients, eta)
    print(
        f"PASS: {len(cases)} examples, {len(steps)} step sizes, "
        "all prefixes and suffix averages over two independent epochs."
    )


if __name__ == "__main__":
    main()
