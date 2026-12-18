"""Exact checks: payoffs, mixed polynomial, largest roots, small block."""

from itertools import product, combinations, combinations_with_replacement
from math import comb, factorial, prod
import sympy as S

x = S.symbols("x")


def P(d, m):
    return S.Poly(
        sum(
            (-1) ** s
            * comb(d, s)
            * S.Rational(factorial(m), factorial(m - s) * m**s)
            * x ** (d - s)
            for s in range(d + 1)
        ),
        x,
    )


for d in (3, 4, 8, 16):
    m = d + 1
    p = P(d, m)
    # Independent Laguerre convention: monic after scaling the argument.
    assert p.as_expr() == S.expand(
        S.assoc_laguerre(d, m - d, m * x) * (-1) ** d * factorial(d) / m**d
    )
    boxes = p.intervals(eps=S.Rational(1, 10**10))
    assert len(boxes) == d and boxes[0][0][0] > 0
    (low, high), _ = boxes[-1]
    assert high < (1 + S.sqrt(S.Rational(d, m))) ** 2
    print(
        "d, reciprocal enclosing endpoints, rounded display",
        d,
        S.N(1 / high, 12),
        S.N(1 / low, 12),
    )

rays = []
for i, j in combinations(range(3), 2):
    for sign in (1, -1):
        u = S.eye(3)[:, i] + sign * S.eye(3)[:, j]
        rays.append(u * u.T / 2)
Z = S.zeros(3)
assert sum(rays, Z) == 2 * S.eye(3)
y = range(1, 7)
W = S.Rational(sum(y), 2)
probs = [v / (2 * W) for v in y]
mass = expected = below = 0
for ix in combinations_with_replacement(range(6), 4):
    p = (
        prod(probs[i] for i in ix)
        * factorial(4)
        / prod(factorial(ix.count(i)) for i in set(ix))
    )
    w = [W * ix.count(i) / (4 * y[i]) for i in range(6)]
    assert sum(a * b for a, b in zip(w, y)) == W
    A = sum((r * t for r, t in zip(rays, w)), Z)
    poly = A.charpoly(x).as_expr()
    expected += p * poly
    mass += p
    # A rational upper bound < the largest zero of P(3,4).
    if (S.Rational(19, 10) * S.eye(3) - A).is_positive_semidefinite:
        below += 1
assert mass == 1 and P(3, 4).eval(S.Rational(19, 10)) < 0 and below > 0
assert S.expand(expected) == P(3, 4).as_expr()
print(
    "126 lists up to order; constant payoff, average polynomial",
    S.expand(expected),
    "norm <=1.9:",
    below,
)


def ex(A):
    return A.applyfunc(S.expand)


w = (-1 + S.I * S.sqrt(3)) / 2
H = []
for i, j in product(range(3), repeat=2):
    a = [0, 1, -(w**j)]
    z = S.Matrix(a[i:] + a[:i])
    H.append(ex(z * z.H / 2))
assert sum(H, Z) == 3 * S.eye(3)
assert all(S.expand((p * q).trace()) == S.Rational(1, 4) for p, q in combinations(H, 2))
coeff = [0, 0, 1 - S.sqrt(3) / 3] * 2 + [1 - S.sqrt(3) / 3] * 2 + [S.sqrt(3) / 3]
B = [ex(a * p) for a, p in zip(coeff, H)]
F = ex(S.eye(3) - sum(B, Z))
assert ex(F * F) == ex((S.sqrt(3) - 1) * F) and F.rank() == 1
assert S.expand(F.trace()) == S.sqrt(3) - 1
for m in (4, 5, 6):
    for T in (S.Rational(m + 7, 5), 3):
        assert 2 + (T - 2) ** 2 < (1 + S.Rational(3, m)) * T**2 / 4
target = [Z for _ in H]
X = S.Matrix([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
D = S.diag(1, w, w * w)
for i, j in product(range(3), repeat=2):
    U = ex(X**i * D**j)
    for p, b in zip(H, B):
        pos = H.index(ex(U * p * U.H))
        target[pos] += ex(U * b * U.H) / 9
assert all(ex(t - (4 - S.sqrt(3)) * p / 9) == Z for t, p in zip(target, H))
print("Hesse orbit exact, rank-one failure, success", (4 - S.sqrt(3)) / 3)
