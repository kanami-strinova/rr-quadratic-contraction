"""Exact checks for word-tree examples. Python 3.10+, standard library only.

The large instance uses only scalar formulas. Small instances separately
check the sum of squares for the reserved operator and follow every order
of the ordinary labels. They also check capped self-adjoint matchings
and their upper-bound multipliers. No floating-point test is needed.
"""

from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations
from math import factorial, prod


def leaf_energy(n, k, denominator):
    """Squared amplitude at the unique leaf after all n-1 ordinary labels."""
    scale = F(n, denominator)
    value = prod(scale * k**2 / (h + k**2) for h in range(1, n))
    closed = (scale * k**2) ** (n - 1) * F(factorial(k**2), factorial(n - 1 + k**2))
    assert value == closed
    return value


def small_tree(n, k):
    """Check exact quadratic forms in coordinates x_w = sqrt(g_w) z_w.

    Set g_root=1 and g_child=g_parent/h, where h counts unused letters.
    Then every ordinary edge contributes (n/D) g_child (k z_w + z_child)^2
    to sum_i <x,B_i x>. Store symmetric forms by their upper triangles.
    """
    denominator = (k + 1) ** 2 + 1
    scale = F(n, denominator)
    letters = range(1, n)
    gram = {
        w: F(factorial(n - 1 - j), factorial(n - 1))
        for j in range(n)
        for w in permutations(letters, j)
    }
    ordinary = defaultdict(F)
    reserved = defaultdict(F)
    transitions = {}
    for w, g in gram.items():
        reserved[w, w] += scale * g  # B_0 >= (n/D) I
        if not w:
            reserved[w, w] += scale * (k + 1) * g
        if len(w) == n - 1:
            reserved[w, w] += scale * k * (k + 1) * g

    for i in letters:
        matched = set()
        for w, g in gram.items():
            if i in w:
                continue
            child = w + (i,)
            assert w not in matched and child not in matched
            matched.update((w, child))
            edge = scale * gram[child]
            ordinary[w, w] += edge * k**2
            ordinary[w, child] += edge * k
            ordinary[child, child] += edge
            # Residual square k * edge * (z_w - z_child)^2.
            reserved[w, w] += edge * k
            reserved[w, child] -= edge * k
            reserved[child, child] += edge * k

            # In the original orthonormal basis this block has rank one.
            # Its positive square root is the block divided by sqrt(trace).
            top = edge * k**2 / g
            bottom = edge / gram[child]
            cross_sq = (edge * k) ** 2 / (g * gram[child])
            assert top * bottom == cross_sq
            trace = top + bottom
            transitions[w, i] = (top**2 / trace, cross_sq / trace)

    for u, v in ordinary.keys() | reserved.keys():
        target = n * gram[u] if u == v else 0
        assert ordinary[u, v] + reserved[u, v] == target

    expected = leaf_energy(n, k, denominator)
    for order in permutations(letters):
        energy = {(): F(1)}
        for i in order:
            following = {}
            for w, mass in energy.items():
                # A fresh letter permits only staying or moving down.
                # Distinct paths end at distinct subwords.
                stay, advance = transitions[w, i]
                child = w + (i,)
                assert w not in following and child not in following
                following[w] = mass * stay
                following[child] = mass * advance
            energy = following
        assert energy[order] == expected
    print(f"n={n}: checked {len(gram)} vertices and {factorial(n - 1)} orders")


def signed_tree(n, cap):
    """Check squared edge weights for symmetric operators with A_i^2 <= cap I."""
    t = [F(0), F(1)]
    for k in range(1, n):
        t.append(min(cap, (n - t[k]) / (n - k)))
    first_cap = next((j for j in range(1, n + 1) if t[j] == cap), n + 1)
    assert all(x == cap for x in t[first_cap:])
    target = [F(1)]
    for m in range(1, n + 1):
        target.append(target[-1] * t[m])
        if m < first_cap:
            # In a prefix not hitting the cap the last multiplier is zero.
            weight = F(0)
            for j in range(m, 1, -1):
                previous = (1 / t[j] - weight) / (n - j + 1)
                assert previous >= 0 and (n - j + 1) * previous + weight == 1 / t[j]
                assert t[j - 1] + (n - j + 1) * t[j] == n
                weight = previous

    def action(w, i):
        k = len(w)
        if i not in w:
            return w + (i,), t[k + 1]
        if i == w[-1]:
            return w[:-1], t[k]
        outgoing = (n - k) * t[k + 1] if k < n else F(0)
        return w, (n - outgoing - t[k]) / (k - 1)

    for m in range(n + 1):
        for w in permutations(range(n), m):
            total = F(0)
            for i in range(n):
                v, square = action(w, i)
                assert action(v, i) == (w, square) and 0 <= square <= cap
                total += square
            assert total == n
            state, energy = (), F(1)
            for i in w:
                state, square = action(state, i)
                energy *= square
            assert state == w and energy == target[m]


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so that assertions are enabled.")
    for n in range(2, 7):
        small_tree(n, 3)
        for cap in (F(1), F(3, 2), F(n)):
            signed_tree(n, cap)
    print("Self-adjoint trees: all prefixes for n=2,...,6 and caps 1, 3/2, n")

    n, k, denominator = 128, 3, 17
    assert denominator == (k + 1) ** 2 + 1
    # Label zero is last with probability 1/n. Its squared action is
    # bounded below by n/D on every vector, including all nonleaf terms.
    lower = leaf_energy(n, k, denominator) / denominator
    # With sum B_i=nI, max ||B_i|| <= n. Use this larger value on the RHS
    # of Theorem 1.2 of arXiv:1803.02435v1 at d=n.
    upper = 1 + F((1 + n) * (n - 1), 2)
    assert 20109 < lower < 20110 and lower > upper
    print(f"n={n}: 20109 < lower bound < 20110, proposed upper bound <= {upper}")

    # Strictly positive variant: replace B_i by (B_i+tau I)/(1+tau).
    # Every nonzero ordinary block eigenvalue exceeds 1. Each forward
    # amplitude retains at least (1-sqrt(tau))/sqrt(1+tau) of its value.
    root_tau = F(1, 1000)
    tau = root_tau**2
    assert F(n, denominator) > 1
    positive = lower * (1 - root_tau) ** (2 * (n - 1)) / (1 + tau) ** n
    assert positive > 15000 > upper
    print(f"Strictly positive variant, tau={tau}: lower bound > 15000")


if __name__ == "__main__":
    main()
