"""AUROC with a bootstrap confidence interval. No sklearn needed."""
from __future__ import annotations

import numpy as np


def auroc(pos_scores, neg_scores) -> float:
    """Probability a random positive outranks a random negative (ties count half)."""
    p = np.asarray(pos_scores, dtype=float)
    n = np.asarray(neg_scores, dtype=float)
    if len(p) == 0 or len(n) == 0:
        return float("nan")
    diff = p[:, None] - n[None, :]
    return float(((diff > 0).sum() + 0.5 * (diff == 0).sum()) / diff.size)


def fit_logistic(X, y, l2: float = 1.0, iters: int = 50):
    """L2-penalized logistic regression fit by Newton's method.

    Features are standardized inside; returns a predict(X_new) -> probability function.
    """
    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=float)
    mu, sd = X.mean(0), X.std(0)
    sd[sd == 0] = 1.0
    Z = np.column_stack([np.ones(len(X)), (X - mu) / sd])
    w = np.zeros(Z.shape[1])
    pen = np.eye(Z.shape[1]) * l2
    pen[0, 0] = 0.0  # don't shrink the intercept
    for _ in range(iters):
        p = 1 / (1 + np.exp(-Z @ w))
        grad = Z.T @ (p - y) + pen @ w
        hess = Z.T @ (Z * (p * (1 - p))[:, None]) + pen
        step = np.linalg.solve(hess, grad)
        w -= step
        if np.abs(step).max() < 1e-8:
            break

    def predict(X_new):
        Zn = np.column_stack([np.ones(len(X_new)), (np.asarray(X_new, dtype=float) - mu) / sd])
        return 1 / (1 + np.exp(-Zn @ w))

    predict.weights = w
    return predict


def grouped_cv_predict(X, y, groups, k: int = 5, seed: int = 0, l2: float = 1.0) -> np.ndarray:
    """Out-of-fold probabilities where every member of a group lands in the same fold.

    Here a group is a protein position, so the model never sees another change
    at the same residue while being tested on it.
    """
    X = np.asarray(X, dtype=float)
    y = np.asarray(y)
    groups = np.asarray(groups)
    uniq = np.unique(groups)
    rng = np.random.default_rng(seed)
    fold_of = dict(zip(uniq, rng.permutation(len(uniq)) % k))
    folds = np.array([fold_of[g] for g in groups])
    out = np.full(len(y), np.nan)
    for f in range(k):
        test = folds == f
        model = fit_logistic(X[~test], y[~test], l2=l2)
        out[test] = model(X[test])
    return out


def bootstrap_auroc(pos_scores, neg_scores, n_boot: int = 2000, seed: int = 0):
    """Return (auroc, lo95, hi95), resampling positives and negatives separately."""
    rng = np.random.default_rng(seed)
    p = np.asarray(pos_scores, dtype=float)
    n = np.asarray(neg_scores, dtype=float)
    stats = [
        auroc(rng.choice(p, len(p)), rng.choice(n, len(n)))
        for _ in range(n_boot)
    ]
    lo, hi = np.percentile(stats, [2.5, 97.5])
    return auroc(p, n), float(lo), float(hi)
