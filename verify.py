"""Interval certificate. Run python verify.py with python-flint 0.9.0."""
from polynomials import *
from flint import arb as R, acb, ctx as prec
import sys
if not __debug__:
    raise RuntimeError('Use Python with assertions enabled.')
prec.prec = 95

def interval(l, r):
    return R((l + r) / 2, R((r - l) / 2).upper())

def evalS(n, k, t0, t1, a):
    # g(w,T) is increasing in each argument.

    def g(w):

        def f(x, t):
            return acb(x, t).lgamma().imag / R(t) if t else x.digamma()
        return f(w.lower(), t0).union(f(w.upper(), t1))
    return g((k + n + a) / 2) + g((k + d - n - a) / 2) - g((k + d + 1 - a) / 2) - g((k + 1 + a) / 2)

def ratio(n, k, t0, t1, a):
    x = Q(k, 2)
    A = a.mid()
    e = (n - 10 + A) / 6

    def l(w, m=1):
        return m * acb(w, t0).lgamma().real.union(acb(w, t1).lgamma().real)
    v = l(x + (d - n - A) / 2) + l(x + (d + 1 - A) / 2) - l(x + (n + A) / 2) - l(x + (1 + A) / 2)
    v += 2 * (l(x + 1 + e) - l(x + R(d) / 2 + 3 - e))
    v += ((n + 1 + A * 2) / 2).lgamma() - ((d + 1 - n - A * 2) / 2).lgamma()
    v += (R(d) / 2 - 4 - 2 * e).lgamma() - (8 + 2 * e).lgamma()
    v += R(0, 24 * a.rad())  # Logarithmic error in the power parameter.
    ee = (n - 10 + a) / 6
    den = prod(((x + 1 + ee - i) ** 2 + R(t0 * t0).union(R(t1 * t1)) for i in range(1, min(4, k // 2) + 1)))
    return v.exp() * prod((R(d - 1) / 2 + i for i in range(4))) / (2 * (ee + 2) * (2 * ee + 3) * (4 * ee * ee + 20 * ee + 27)) / den

def coefflist(f):
    dc = f.to_dict()
    return [[R(dc.get((0, j, k), 0)) for j in range(int(f.degrees()[1]) + 1)] for k in range(int(f.degrees()[2]) + 1)]

def val(P, u, y):

    def h(l, t):
        a = l[-1]
        for b in l[-2::-1]:
            a = a * t + b
        return a
    return h([h(l, u) for l in P], y)

def cert(n, k, P, A, B, L, U, dep=0, old=False):
    a = interval(A, B)
    t = interval(L, U)
    z = (k - 1 + a) / 2
    S = evalS(n, k, L, U, a)
    Q0 = (t * S).cos() + z * (t * S).sinc() * S
    f = 0
    if not old:
        f = val(P, a / 6, R(L * L).union(R(U * U)))
        if k > 0 and f > 0:
            return 1
        Q0 += (z * z + R(L * L).union(R(U * U))) * f * ratio(n, k, L, U, a)
    if Q0 > 0:
        return 1
    if dep > 37:
        print('FAIL', n, k, float(A), float(B), float(L), float(U), Q0, f, S, flush=True)
        raise ValueError
    if (B - A) * 40 > U - L:
        m = (A + B) / 2
        return cert(n, k, P, A, m, L, U, dep + 1, old) + cert(n, k, P, m, B, L, U, dep + 1, old)
    m = (L + U) / 2
    return cert(n, k, P, A, B, L, m, dep + 1, old) + cert(n, k, P, A, B, m, U, dep + 1, old)

def strictly_positive(f):
    return f[(0, 0, 0)] > 0 and min(f.coeffs()) > 0


def verify_pair(dimension, n, threshold, vector):
    global d
    d = dimension
    print("Pair", d, n, flush=True)
    a0 = Q(threshold, 1000)
    limit = a0 + Q(1, 1000)
    c0 = cert(n, 0, None, a0, a0, Q(0), Q(8), old=True)
    c1 = cert(n, 1, None, Q(0), Q(0), Q(0), Q(8), old=True)
    print("Original form, degrees zero and one:", c0, c1, flush=True)
    transfer = polys(d, n, 4, [Q(w, 1000) for w in vector])
    master = transfer()
    assert tuple(master.degrees()) == (16, 22, 8)
    center, radius = Q(26, 1000), Q(261, 10000)
    tail = low(master.compose(x + 20, u + center, y), radius)
    assert strictly_positive(tail) and len(tail) == 81
    print("Angular tail verified. Positive coefficients:", len(tail), flush=True)
    counts = []
    for k in range(40):
        f = transfer(k) if k < 8 else master.compose(O * Q(k, 2), u, y)
        g = low(f.compose(x, u + center, y), radius)
        assert strictly_positive(g.compose(x, u, y + 64))
        if k > 0:
            degree = g.degrees()[-1]
            transformed = sum(
                w * (1+y)**(degree-j) * (64*y)**j
                for (_, _, j), w in g.terms()
            )
            if strictly_positive(transformed):
                continue
        count = cert(n, k, coefflist(f), Q(0), limit, Q(0), Q(8))
        counts.append(count)
        print("Degree", k, "accepted rectangles", count, flush=True)
    print("Corrected form total:", sum(counts), flush=True)
    print("Passed", d, n, flush=True)


cases = [
    (16, 6, 310, [-2205, 18011, -9277]),
    (15, 7, 250, [-4068, 36245, -18257]),
    (15, 8, 250, [-13087, 61735, -21467]),
    (15, 9, 180, [-20151, 98383, -34191]),
    (15, 10, 120, [-25183, 124701, -42500]),
]
if __name__ == "__main__":
    assert set(sys.argv[1:]) <= {str(case[1]) for case in cases}
    for case in cases:
        if len(sys.argv) == 1 or str(case[1]) in sys.argv[1:]:
            verify_pair(*case)
    if len(sys.argv) == 1:
        print("All five pairs passed.")
