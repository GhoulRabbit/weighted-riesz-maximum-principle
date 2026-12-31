"""Exact arithmetic for the weighted triangle kernels."""
from flint import fmpq_mpoly_ctx as Ctx, fmpq as Q
from math import prod
from itertools import combinations_with_replacement, permutations
ctx = Ctx.get(('x', 'u', 'y'))
x, u, y = ctx.gens()
O = x * 0 + 1
bas = []
for a, b, c in combinations_with_replacement(range(1, 8), 3):
    if a + b + c != 9:
        continue
    rows = sorted({(p, q, r) for p, q, r in permutations((a, b, c)) if p <= q})
    for z in rows[1:]:
        bas.append([(*rows[0], -1), (*z, 1)])

def polys(d, s, h, W):
    ee = Q(s + 2 * h - 18, 6)
    e = u + ee
    D = Q(d, 2) + h
    H = 2 * (e + 2) * (2 * e + 3) * (4 * e ** 2 + 20 * e + 27)
    basis = [
        [
            0,
            -4 * (e + 2) * (e + 3) * (4 * e ** 2 + 20 * e + 27),
            2 * (e + 2) * (2 * e + 7) * (4 * e ** 2 + 20 * e + 27),
            8 * (e + 2) * (4 * e ** 2 + 20 * e + 27),
            -2 * (e + 2) * (2 * e + 7) * (4 * e ** 2 + 20 * e + 27),
            0,
            H,
            0,
            0
        ],
        [
            0,
            -2 * (e + 3) * (2 * e + 3) * (2 * e + 7),
            2 * (e + 3) * (2 * e + 3) * (2 * e + 7),
            -2 * (2 * e + 3) * (4 * e ** 3 + 28 * e ** 2 + 61 * e + 36),
            2 * (e + 3) * (2 * e + 3) ** 2 * (2 * e + 7),
            -4 * (e + 2) * (e + 3) * (2 * e + 3) * (2 * e + 7),
            0,
            H,
            0
        ],
        [
            0,
            -2 * (e + 3) * (2 * e + 3) * (2 * e + 5) * (2 * e + 7),
            2 * (e + 3) * (2 * e + 3) * (2 * e + 5) * (2 * e + 7),
            12 * (e + 3) * (2 * e + 3) * (2 * e + 5),
            -2 * (2 * e + 3) * (2 * e + 7) * (4 * e + 9),
            -2 * (e + 2) * (2 * e + 3) ** 2 * (2 * e + 7),
            0,
            0,
            H
        ]
    ]
    weights = [sum((z * w for z, w in zip(q, W))) for q in zip(*basis)]

    def B(p):
        # a + iT b. The second factor is x+D-1-j-e-iT.
        a, b = (O, 0)
        for j in range(1, p):
            t = (x + j + e) * (x + D - 1 - j - e) + y
            a, b = (a * t - y * b * (D - 1 - 2 * j - 2 * e), b * t + a * (D - 1 - 2 * j - 2 * e))
        return (a, b)

    def C0(r):
        return prod(((D - 9 - 2 * e + j) * (8 + 2 * e - j) for j in range(1, r)))
    P = 0
    for row, w in zip(bas, weights):
        for p, q, r, c in row:
            a, b = B(p)
            g, f = B(q)
            P += w * c * C0(r) * (a * g + y * b * f)
    P, rem = divmod(P, y)
    assert not rem
    # Gegenbauer recurrence in rational functions of x.
    v = {0: (O, O)}
    for i in range(h):
        l = Q(d, 2) - 1 + i
        m = {}
        for j, (a, b) in v.items():
            k = 2 * x - 2 * j
            g = 2 * (2 * l + 1) * (k + l)
            f = k * (k - 1)
            for J, w in [(j, g + f), (j + 1, -f)]:
                p, q = m.get(J, (0, O))
                c, z = (p * b * g + q * a * w, q * b * g)
                r = c.gcd(z) * z.leading_coefficient()
                m[J] = (c / r, z / r)
        v = m

    def transfer(k=None):
        if k is None:
            X = x
            t = h
        else:
            X = O * Q(k, 2)
            t = min(k // 2, h)
        Q0 = O
        for j in range(t + 1):
            b = v[j][1].compose(X, u, y)
            Q0 = Q0 * b / Q0.gcd(b)
        F = 0
        for j in range(t + 1):
            a, b = v[j]
            a = a.compose(X, u, y)
            b = b.compose(X, u, y)
            F += a * (Q0 / b) * P.compose(X - j, u, y) * prod(((X + D - 1 - e - i if i <= j else X + 1 + e - i) ** 2 + y for i in range(1, t + 1)))
        assert F
        F, rem = divmod(F, Q0)
        assert not rem
        return F
    return transfer

def low(F, r):
    # Lower bound for each coefficient in x,y when |u| <= r.
    return sum(((w if not j else -abs(w) * r ** j) * x ** i * y ** k for (i, j, k), w in F.terms()))
