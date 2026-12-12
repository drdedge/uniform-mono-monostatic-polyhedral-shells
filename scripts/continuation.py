"""Try moving the surface centroid to the origin on two polar seed meshes."""

import clarabel
import numpy as np
import scipy.sparse as sp

from sq import blockers, graph, jacobian, metrics, read


def run(seed):
    x = read(seed)
    ind = graph(x)
    i, j, _, _, face, neighbor = ind
    g, a, b, _c, p = metrics(x, ind)
    bv = blockers(x, i, j, a)
    bf = blockers(p, face, neighbor, b)
    be = np.flatnonzero(i < j)
    st = clarabel.DefaultSettings()
    st.verbose = False
    st.max_threads = 1
    st.tol_gap_abs = 1e-11
    st.tol_gap_rel = 1e-9
    st.tol_feas = 1e-10
    st.max_iter = 70
    reg = 0.01
    for it in range(450):
        g, dg, val, J = jacobian(x, ind, bv, bf, be)
        A = sp.bmat(
            [
                [
                    sp.csr_matrix(np.vstack((dg, x.ravel()))),
                    sp.csc_matrix(np.r_[g, 0][:, None]),
                ],
                [-J, None],
                [None, sp.csc_matrix([[1.0]])],
            ],
            format="csc",
        )
        P = sp.diags(np.r_[np.full(x.size, reg), 0], format="csc")
        sol = clarabel.DefaultSolver(
            P,
            np.r_[np.zeros(x.size), -np.linalg.norm(g)],
            A,
            np.r_[np.zeros(4), val - 2e-6, 1.0],
            [clarabel.ZeroConeT(4), clarabel.NonnegativeConeT(len(val) + 1)],
            st,
        ).solve()
        if "Solved" not in str(sol.status):
            break
        delta = np.array(sol.x[:-1]).reshape(-1, 3)
        t = sol.x[-1]
        y = x + delta
        gg, vv, ff, cc, _ = metrics(y, ind)
        v = np.r_[vv[bv], ff[bf], cc[be]]
        if it % 10 == 0:
            print(it, np.linalg.norm(g), t, val.min(), reg, flush=True)
        if v.min() > 2 * np.linalg.norm(gg):
            print("Candidate requires exact verification", seed)
            break
        cost = np.maximum(2e-6 - v, 0) @ np.array(sol.z[4:-1])
        quality = cost / max(reg * np.sum(delta**2), 1e-12)
        if quality < 1.5 and v.min() > -0.01:
            x = y
        reg = np.clip(
            reg
            * (
                2
                if quality > 1.5 or v.min() < -0.01
                else 1.3
                if quality > 0.75
                else 0.7
                if quality < 0.35
                else 0.95
            ),
            1e-6,
            1e3,
        )


if __name__ == "__main__":
    for seed in ("112", "188"):
        print("seed", seed)
        run(seed)
