"""Numerical exploration. Never an input to a proof."""

from pathlib import Path

import clarabel
import numpy as np
import scipy.sparse as sp
from scipy.spatial import ConvexHull
from scipy.spatial.distance import pdist


def read(seed):
    if seed in ("112", "188"):
        name = "granaria112" if seed == "112" else "oceanswave188"
        a = np.loadtxt(Path(__file__).resolve().parents[1] / "data" / (name + ".txt"))
        return a[:, :3] / a[:, 3:]
    if seed == "331":
        seed = Path(__file__).resolve().parents[1] / "data/mono331.xyz"
    if seed == "269":
        seed = Path(__file__).resolve().parents[1] / "proof/control.xyz"
    return np.loadtxt(seed) / 1e11


def dot(x, y):
    return (x * y).sum(axis=1)


def norm(x):
    return np.sqrt(dot(x, x))


def unit(x):
    return x / norm(x)[:, None]


def graph(x):
    h = ConvexHull(x)
    t = h.simplices.copy()
    a, b, c = x[t.T]
    flip = dot(np.cross(b - a, c - a), a) < 0
    t[flip] = t[flip, ::-1]
    i, j, k = [np.roll(t, -r, axis=1).ravel() for r in range(3)]
    code = i.astype(int) * len(x) + j
    rev = code.argsort()[np.searchsorted(np.sort(code), j.astype(int) * len(x) + i)]
    return i, j, k, k[rev], np.arange(len(t)).repeat(3), rev // 3


def metrics(x, G):
    i, j, k, r, _l, _s = G
    a, b, c, y = x[i], x[j], x[k], x[r]
    cross = np.cross(b - a, c - a)
    n = unit(cross)
    w = norm(cross)
    g = w @ (a + b + c) / (3 * w.sum())
    e = unit(b - a)
    u = np.cross(n, e)
    return g, dot(a, e), dot(a, u), dot(a - y, n), n[::3] / dot(a, n)[::3, None]


def blockers(p, i, j, q):
    n = norm(p)
    v = np.where(n[i] < n[j], q, -1e6)
    m = np.full(len(p), -np.inf)
    np.maximum.at(m, i, v)
    m[n.argmax()] = np.inf
    chosen = np.flatnonzero((v == m[i]) & (v > -1e6))
    if len(chosen) != len(p) - 1:
        raise ValueError("disconnected blockers")
    return chosen


def score(x, verbose=False):
    G = graph(x)
    g = metrics(x, G)[0]
    x = x - g
    _, a, b, c, p = metrics(x, G)
    if verbose:
        print(
            len(x),
            "center",
            g,
            "margin",
            min(abs(a).min(), abs(b).min()) / max(pdist(x)),
            "convexity",
            c.min(),
            "diam",
            max(pdist(x)),
            flush=True,
        )
    i, j, _k, _r, face, neighbor = G
    try:
        bv = blockers(x, i, j, a)
        bf = blockers(p, face, neighbor, b)
    except ValueError:
        return -1
    return min(a[bv].min(), b[bf].min()) / max(pdist(x))


def jacobian(x, G, bv, bf, be):
    """Surface centroid, its Jacobian, selected scores and their sparse Jacobian.

    E and F are relative vectors in a fixed oriented corner of the triangulation.
    e, u, n are respectively along E, toward F within the face, and outward.
    r indexes the vertex opposite E in the other incident triangle.
    """
    i, j, k, r, _face, _neighbor = G
    a, b, c, y = x[i], x[j], x[k], x[r]
    E = b - a
    F = c - a
    W = a - y
    N = np.cross(E, F)
    n = unit(N)
    L = norm(E)[:, None]
    e = E / L
    u = np.cross(n, e)
    w = norm(N)
    h = w[:, None] / L

    def q(a, b):
        return dot(a, b)[:, None]

    xi = q(F, e) / L
    bary = (a + b + c) / 3
    center = w @ bary / w.sum()
    dg = np.zeros((3, len(x), 3))
    # Counting every oriented flag means each corner is counted once here.
    for d in range(3):
        grad = (
            w[:, None] * np.eye(3)[d]
            + 3 * (bary - center)[:, d : d + 1] * np.cross(b - c, n)
        ) / w.sum()
        for j0 in range(3):
            dg[d, :, j0] = np.bincount(i, grad[:, j0], minlength=len(x))
    # analytic derivatives wrt first corner, E, F and opposing point
    face_grad = (q(a, n) / h) * n
    dc = -(q(W, u) / h) * n
    z = np.zeros_like(a)
    data = []
    idx = []
    for keep, base, de, df, dy in [
        (bv, e, (a - q(a, e) * e) / L, z, z),
        (bf, u, -q(a, e) * u / L - xi * face_grad, face_grad, z),
        (be, n, -q(W, e) * n / L - xi * dc, dc, -n),
    ]:
        data.append(np.stack((base - de - df, de, df, dy), axis=1)[keep])
        idx.append(np.stack((i, j, k, r), axis=1)[keep])
    J = sp.csr_matrix(
        (
            np.concatenate(data).ravel(),
            (np.concatenate(idx)[:, :, None] * 3 + np.arange(3)).ravel(),
            12 * np.arange(sum(map(len, idx)) + 1),
        ),
        shape=(sum(map(len, idx)), x.size),
    )
    J.eliminate_zeros()
    vals = np.r_[dot(a, e)[bv], dot(a, u)[bf], dot(W, n)[be]]
    return center, dg.reshape(3, -1), vals, J


def solver(
    x,
    steps=100,
    goal=0.1,
    reg=0.1,
    convex=1e-6,
    verbose=True,
    all_signs=False,
    probe=False,
    cut=(),
):
    G = graph(x)
    g, a, b, _c, p = metrics(x, G)
    i, j, _k, _r, face, neighbor = G
    bv = blockers(x, i, j, a)
    bf = blockers(p, face, neighbor, b)
    if all_signs:
        bv = bf = np.arange(len(i))
    be = np.r_[
        np.setdiff1d(np.flatnonzero(i < j), list(cut)), np.array(cut, int)
    ].astype(int)
    q = len(cut)
    n = len(bv) + len(bf)
    sym = np.r_[np.sign(a), np.sign(b), np.ones(len(be))] if all_signs else None
    st = clarabel.DefaultSettings()
    st.verbose = False
    st.max_threads = 1
    st.tol_gap_abs = 1e-11
    st.tol_gap_rel = 1e-9
    st.tol_feas = 1e-10
    st.max_iter = 70
    best = x
    best_score = -1
    for it in range(steps):
        g, dg, val, J = jacobian(x, G, bv, bf, be)
        if all_signs:
            J = sp.diags(sym) @ J
            val *= sym
        val[n : len(val) - q] -= convex
        A = sp.bmat(
            [
                [sp.csr_matrix(np.vstack((dg, x.ravel()))), None],
                [-J, sp.csc_matrix(np.r_[np.ones(n), np.zeros(len(be))][:, None])],
                [None, sp.csc_matrix([[1.0]])],
            ],
            format="csc",
        )
        P = sp.diags(np.r_[np.full(x.size, reg), 0], format="csc")
        cones = (
            [clarabel.ZeroConeT(4), clarabel.NonnegativeConeT(len(val) + 1)]
            if not q
            else [
                clarabel.ZeroConeT(4),
                clarabel.NonnegativeConeT(len(val) - q),
                clarabel.ZeroConeT(q),
                clarabel.NonnegativeConeT(1),
            ]
        )
        sol = clarabel.DefaultSolver(
            P, np.r_[np.zeros(x.size), -1.0], A, np.r_[-g, 0, val, goal], cones, st
        ).solve()
        if "Solved" not in str(sol.status):
            if verbose:
                print("stop", sol.status)
            break
        delta = np.array(sol.x[:-1]).reshape(-1, 3)
        t = sol.x[-1]
        if probe:
            return t, float(np.sum(delta**2)), norm(delta).max()
        if verbose and it % 5 == 0:
            print(
                "iter",
                it,
                f"reg {reg:.2g}",
                f"g {np.linalg.norm(g):.3g}",
                f"t {t:.5g}",
                f"min {val[:n].min():.5g}",
                f"conv {val[n:].min():.3g}",
                f"step {norm(delta).max():.3g}",
                flush=True,
            )
        y = x + delta
        gg, vv, ff, cc, _ = metrics(y, G)
        v = np.r_[vv[bv], ff[bf], cc[be]]
        if all_signs:
            v *= sym
        m = v[:n].min() - np.linalg.norm(gg)
        if (
            m > best_score
            and v[n : len(v) - q].min() > 0
            and (not q or max(abs(v[-q:])) < 1e-10)
        ):
            best_score = m
            best = y - gg
            if m >= goal * 0.99:
                break
        err = np.r_[v[:n] - t, v[n:] - convex]
        if q:
            err[-q:] = v[-q:]
        cost = abs(np.array(sol.z[:3]) @ gg) + np.maximum(-err, 0) @ np.array(
            sol.z[4:-1]
        )
        quality = cost / max(reg * np.sum(delta**2), 1e-12)
        if quality < 4 or it < 2:
            x = y
        reg = np.clip(
            reg
            * (
                1
                if q
                else 3
                if quality > 4
                else 1.6
                if quality > 0.9
                else 0.5
                if quality < 0.35
                else 0.9
            ),
            1e-6,
            1e3,
        )
    return best
