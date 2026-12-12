"""Exploratory SQP for independent Euclidean vertex errors. No proof imports."""

import sys

import clarabel
import numpy as np
import scipy.sparse as sp
from scipy.spatial.distance import pdist

from sq import graph, jacobian, metrics


def optimize(x, steps, output):
    x = x / max(pdist(x))
    graph0 = graph(x)
    x -= metrics(x, graph0)[0]
    i, j = graph0[:2]
    all_flags = np.arange(len(i))
    edges = np.flatnonzero(i < j)
    indices = (all_flags, all_flags, edges)
    size = 2 * len(i)
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.max_threads = 1
    settings.tol_gap_abs = 1e-12
    settings.tol_gap_rel = 1e-9
    settings.tol_feas = 1e-10
    settings.max_iter = 80
    best = 0
    reg = 1.0
    for it in range(steps):
        center, dg, m, mat = jacobian(x, graph0, *indices)
        if it == 0:
            signs = np.sign(m)
        m *= signs
        mat = sp.diags(signs) @ mat
        # Approximate support function of a product of error balls.
        sums = mat.power(2) @ sp.kron(sp.eye(len(x)), np.ones((3, 1)))
        slopes = sums.sqrt().sum(axis=1).A1
        slopes[:size] += 3
        slopes[size:] *= 1.15
        weights = slopes / 50.0
        A = sp.bmat(
            [
                [sp.csr_matrix(np.vstack((dg, x.ravel()))), None],
                [-mat, sp.csc_matrix(weights[:, None])],
            ],
            format="csc",
        )
        P = sp.diags(np.r_[np.full(x.size, reg), 0.0], format="csc")
        sol = clarabel.DefaultSolver(
            P,
            np.r_[np.zeros(x.size), -1.0],
            A,
            np.r_[-center, 0, m],
            [clarabel.ZeroConeT(4), clarabel.NonnegativeConeT(len(m))],
            settings,
        ).solve()
        if "Solved" not in str(sol.status):
            print(sol.status)
            break
        delta = np.array(sol.x[:-1]).reshape(-1, 3)
        t = sol.x[-1]
        y = x + delta
        g, a, b, c, _ = metrics(y, graph0)
        margins = np.r_[a, b, c[edges]] * signs
        score = min((margins - np.linalg.norm(g)) / slopes) / max(pdist(y))
        if score > best:
            best = score
            np.savetxt(output, np.rint(1e12 * (y - g)), fmt="%d")
        residual = np.maximum(weights * t - margins, 0.0)
        cost = abs(np.dot(sol.z[:3], g)) + residual @ sol.z[4:]
        ratio = cost / max(reg * np.sum(delta**2), 1e-13)
        if it % 5 == 0:
            print(it, reg, ratio, t / 50, score, best, flush=True)
        if ratio < 3:
            x = y
        reg = np.clip(
            reg
            * (
                3 if ratio > 3 else 1.6 if ratio > 0.9 else 0.5 if ratio < 0.35 else 0.9
            ),
            1e-6,
            1e4,
        )


if __name__ == "__main__":
    optimize(np.loadtxt(sys.argv[1]), int(sys.argv[2]), sys.argv[3])
