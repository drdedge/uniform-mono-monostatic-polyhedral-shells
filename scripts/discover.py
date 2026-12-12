"""Exploratory construction recipes, independent of proof replay. Run from scripts/."""

from argparse import ArgumentParser
from pathlib import Path

import numpy as np
from scipy.spatial.distance import pdist

from sq import read, score, solver


def save(directory, name, x):
    if score(x, True) <= 0:
        raise ValueError("candidate failed floating-point screen")
    np.savetxt(directory / f"{name}{len(x)}.xyz", np.rint(x * 1e11), fmt="%d")


def ladder(x):
    t = 2e-6
    for _ in range(30):
        y = solver(x, 30, t, reg=0.02, verbose=False)
        m = score(y)
        if m > 0:
            x = y
        if m * max(pdist(x)) < t * 0.97:
            break
        t *= 1.75
    return x


def finish(x):
    for goal in [4e-6, 1e-5, 2e-5, 4e-5, 8e-5]:
        y = solver(x, 15, goal=goal, reg=0.15, verbose=False)
        m = score(y)
        if m <= 1e-8:
            break
        x = y
        if m * max(pdist(y)) < 0.99 * goal:
            break
    best = score(x) * max(pdist(x))
    y = solver(x, 15, goal=best * 0.99, reg=0.15, verbose=False, all_signs=True)
    return y if score(y) > 0 else x


def simplify(x, pairs):
    """Contract u,v into the midpoint retained at v. A repeated index deletes u."""
    y = x.copy()
    for u, v in pairs:
        y[v] = (x[u] + x[v]) / 2
    y = np.delete(y, [u for u, v in pairs], axis=0)
    z = solver(y, 25 if len(x) >= 267 else 13, goal=2e-6, reg=0.1, verbose=False)
    if score(z) <= 1e-8:
        raise ValueError(f"refit failed on {pairs}")
    return z


def construct(seed, directory):
    x = ladder(read(seed))
    if seed == "269":
        save(directory, "seed", x)
        # The reduction used a different first regularizer from the
        # independent ascent at fixed vertex count.
        y = solver(x, 20, goal=0.00014, reg=0.2, all_signs=True, verbose=False)
        for pairs in [
            [(251, 251), (69, 69)],
            [(257, 257)],
            [(198, 198)],
            [(174, 176)],
            [(213, 213)],
            [(124, 124)],
            [(113, 113)],
            [(109, 109)],
        ]:
            y = simplify(y, pairs)
            if len(y) == 264:
                save(directory, "small", finish(y))
        y = finish(y)
        save(directory, "small", y)
        save(directory, "small", finish(simplify(y, [(115, 116)])))
        target = 0.00014
        steps = 4
    else:
        target = 0.0009
        steps = 3
    for _ in range(steps):
        x = solver(x, 20, goal=target, reg=0.3, all_signs=True, verbose=False)
        target *= 1.2
    save(directory, "robust", x)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("seed", choices=["269", "331"])
    parser.add_argument(
        "directory", type=Path, help="new directory for trial coordinates"
    )
    args = parser.parse_args()
    args.directory.mkdir()
    construct(args.seed, args.directory)
