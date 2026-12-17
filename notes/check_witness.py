"""Check sample witness orders for the fixed-dimensional lower bound.

Uses no third-party libraries. This checks the path and tightness, not the
large-deviation upper bound or how often the witnesses occur.
"""

from math import cos, fsum, isclose, isqrt, pi, sin
from random import Random


def dot(x, y):
    return fsum(a * b for a, b in zip(x, y))


def witness(b, r, seed):
    rng = Random(seed)
    rows = []
    L = isqrt(r)
    if b == 2:
        L -= L % 2
        for l in range(L):
            t = l * pi / L
            rows += [(cos(t), sin(t))] * (1 + (r - L // 2) * (l in (0, L // 2)))
        x = (0, 1)
        predicted = cos(pi / L) ** (2 * (L - 1))
    else:
        # Even slots are holds, odd slots are rotations. Only the rotation
        # normals in the specified order can change the state.
        slots = [[] for _ in range(2 * b - 1)]
        moving = [[] for _ in range(b - 1)]

        def in_plane(j, a, c):
            u = [0.0] * b
            u[j], u[j + 1] = a, c
            return tuple(u)

        for j in range(b - 1):
            for l in range(1, L + 1):
                t = l * pi / (2 * L)
                moving[j].append(in_plane(j, -sin(t), cos(t)))
                slots[2 * ((j + 2) % b)].append(in_plane(j, cos(t), sin(t)))
        for j in range(b):
            choices = [s for s in range(2 * b - 1) if abs(s - 2 * j) > 1]
            copies = r - L * (1 + (0 < j < b - 1))
            u = tuple(float(j == i) for i in range(b))
            for _ in range(copies):
                slots[rng.choice(choices)].append(u)
        for s, slot in enumerate(slots):
            rng.shuffle(slot)
            if s % 2:
                for u in moving[s // 2]:
                    slot.insert(rng.randrange(len(slot) + 1), None)
                block = iter(moving[s // 2])
                slot = [next(block) if u is None else u for u in slot]
            rows.extend(slot)
        x = (1,) + (0,) * (b - 1)
        predicted = cos(pi / (2 * L)) ** (2 * L * (b - 1))
    assert len(rows) == b * r
    assert all(isclose(dot(u, u), 1, abs_tol=1e-13) for u in rows)
    cols = list(zip(*rows))
    for i in range(b):
        for j in range(b):
            assert abs(dot(cols[i], cols[j]) - r * (i == j)) < 1e-10
    for u in rows:
        a = dot(x, u)
        x = tuple(y - a * z for y, z in zip(x, u))
    assert abs(dot(x, x) - predicted) < 1e-11
    return dot(x, x)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for b in (2, 3, 4, 7):
        for r in (64, 256, 1024):
            for seed in range(3):
                value = witness(b, r, seed)
            print(f"b={b} r={r:4} squared survival={value:.8f}")
