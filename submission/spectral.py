"""Numerical stress checks, not estimators of a universal guarantee."""

import numpy as np

rng = np.random.default_rng(52417)
for d, r in [(24, 2), (60, 3), (96, 2)]:
    m = (r - 1) * d + int(np.ceil(np.sqrt(2 * r * d)))
    n = d * d
    G = rng.normal(size=(d, n)) / np.sqrt(d)
    W = (d / n) * (G @ G.T)
    L, U = np.linalg.eigh(W)
    R = (U / np.sqrt(L)) @ U.T
    X = np.sqrt(d / n) * R @ G
    assert np.max(abs(X @ X.T - np.eye(d))) < 1e-11
    # Select the shortest columns after seeing the whole instance.
    I = np.argsort(np.linalg.norm(G, axis=0))[:m]
    weights = 1 / (np.linalg.norm(G[:, I], axis=0) ** 2)
    B = G[:, I]
    C = B @ np.diag(weights) @ B.T
    limit = np.linalg.eigvalsh(R @ C @ R)[-1]
    F = W - C / limit
    assert np.linalg.eigvalsh(F)[0] > -1e-10
    nullity = int((np.linalg.eigvalsh(F) < 1e-10).sum())
    assert nullity == 1 and m + d - nullity > r * d  # PSD alone is insufficient
    h = max(1, d // 8)

    def top(w):
        return np.mean(np.linalg.eigvalsh((B * w) @ B.T)[-h:])

    val = top(np.ones(m))
    assert (
        np.mean([top(np.roll(weights, j)) for j in range(m)])
        >= val * weights.mean() - 1e-10
    )
    # Direct Frobenius projection vs squared singular-value sum.
    left, s, vt = np.linalg.svd(B, full_matrices=False)
    assert abs(np.linalg.norm(left[:, :h].T @ B) ** 2 / h - val) < 1e-10
    assert abs(np.linalg.norm(B @ vt[:h, :].T) ** 2 / h - val) < 1e-10
    print("d,r,m,nullity,rank excess", d, r, m, nullity, m + d - nullity - r * d)
print(
    "whitening, PSD but oversized branch, permutation convexity, both variational forms passed"
)
