# mc4.py — CSP annealer v4 (mixed moves + block reassignment)

```python
"""CSP annealer v4: mixed moves (single flips, row 2-flips, block reassignment
row-swaps), reheat, warm start. Energy = sum (dot - target)^2."""
import numpy as np, json, math, time, sys

D0 = 21749834765120955957570033487096215609802752
REC = math.log10(D0)

def target_gram(n, assign):
    T = np.full((n, n), -1.0)
    for i in range(n):
        for j in range(n):
            if i != j and assign[i] == assign[j]:
                T[i, j] = 3.0
    np.fill_diagonal(T, float(n))
    return T

def E_of(G, T, tri):
    return float(((G - T)[tri] ** 2).sum())

def verify_exact(A):
    n = len(A)
    M = [row[:] for row in A.tolist()]
    sign = 1; prev = 1
    for k in range(n - 1):
        if M[k][k] == 0:
            for r in range(k + 1, n):
                if M[r][k] != 0:
                    M[k], M[r] = M[r], M[k]; sign = -sign; break
        piv = M[k][k]
        for i in range(k + 1, n):
            for jj in range(k + 1, n):
                M[i][jj] = (M[i][jj] * piv - M[i][k] * M[k][jj]) // prev
            M[i][k] = 0
        prev = piv
    return M[n - 1][n - 1] * sign

def T_row(n, assign, i):
    row = np.full(n, -1.0)
    row[assign == assign[i]] = 3.0
    row[i] = float(n)
    return row

def solve(n, sizes, seed, seconds, A0, tag, noise0=8.0, n_pairs=16, report=30):
    rng = np.random.default_rng(seed)
    tri = np.triu_indices(n, 1)
    assign = np.concatenate([np.full(s, b) for b, s in enumerate(sizes)])
    T = target_gram(n, assign)
    A = A0.copy()
    G = A @ A.T
    E = E_of(G, T, tri)
    best_E, best_A, best_assign = E, A.copy(), assign.copy()
    t_end = time.time() + seconds
    it = 0
    noise = noise0
    last = time.time()
    while time.time() < t_end:
        for i in rng.permutation(n):
            if time.time() > t_end: break
            it += 1
            mvt = rng.random()
            if mvt < 0.75:
                R = G[i, :] - T[i, :]
                if rng.random() < 0.5:
                    S = A.T @ R
                    dE1 = -4.0 * A[i, :] * S + 4.0 * (n - 1)
                    idx = np.argpartition(dE1, 3)[:3]
                    j = idx[rng.integers(len(idx))] if rng.random() < 0.7 else rng.integers(n)
                    a = A[i, j]; col = A[:, j]
                    d = -2.0 * a * col; d[i] = 0.0
                    newdev = R + d
                    dE = float((newdev ** 2).sum() - (R ** 2).sum())
                    if dE <= 0 or rng.random() < math.exp(-dE / (16.0 * noise)):
                        A[i, j] = -a; newG = G[i, :] + d
                        G[i, :] = newG; G[:, i] = newG; E += dE
                else:
                    cands = rng.choice(n, size=2 * n_pairs, replace=False).reshape(n_pairs, 2)
                    Ai = A[i, :]
                    bdE, bj, bd = None, None, None
                    for c1, c2 in cands:
                        u = Ai[c1] * A[:, c1]; v = Ai[c2] * A[:, c2]
                        d = -2.0 * (u + v); d[i] = 0.0
                        nd = R + d
                        dE = float((nd ** 2).sum() - (R ** 2).sum())
                        if bdE is None or dE < bdE:
                            bdE, bj, bd = dE, (c1, c2), d
                    if bdE is not None and (bdE <= 0 or rng.random() < math.exp(-bdE / (16.0 * noise))):
                        A[i, bj[0]] *= -1; A[i, bj[1]] *= -1
                        newG = G[i, :] + bd
                        G[i, :] = newG; G[:, i] = newG; E += bdE
            else:
                others = np.where(assign != assign[i])[0]
                if len(others):
                    j = others[rng.integers(len(others))]
                    Ri = G[i, :] - T[i, :]; Rj = G[j, :] - T[j, :]
                    newdev_i = G[i, :] - T[j, :]
                    newdev_j = G[j, :] - T[i, :]
                    dE = float((newdev_i ** 2).sum() - (Ri ** 2).sum() + (newdev_j ** 2).sum() - (Rj ** 2).sum())
                    if dE <= 0 or rng.random() < math.exp(-dE / (16.0 * noise)):
                        ai, aj = assign[i], assign[j]
                        assign[i], assign[j] = aj, ai
                        T[i, :] = T_row(n, assign, i); T[:, i] = T[i, :]
                        T[j, :] = T_row(n, assign, j); T[:, j] = T[j, :]
                        E += dE
            if E < best_E - 1e-9:
                best_E, best_A, best_assign = E, A.copy(), assign.copy()
                if E <= 0:
                    return best_A, best_assign, 0, it
        noise *= 0.9
        if noise < 0.5:
            noise = noise0 * (0.4 + 0.6 * rng.random())
            A = best_A.copy(); assign = best_assign.copy()
            T = target_gram(n, assign)
            for _ in range(int(10 + 60 * rng.random())):
                r = rng.integers(n)
                if rng.random() < 0.5:
                    c1, c2 = rng.choice(n, size=2, replace=False)
                    A[r, c1] *= -1; A[r, c2] *= -1
                else:
                    A[r, rng.integers(n)] *= -1
            G = A @ A.T
            E = E_of(G, T, tri)
        if time.time() - last > report:
            last = time.time()
            print(f"[{tag}] t={time.time()-(t_end-seconds):.0f}s it={it} bestE={best_E:.0f} curE={E:.0f} noise={noise:.1f}", flush=True)
    return best_A, best_assign, best_E, it

if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--blocks", type=str, required=True)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--seconds", type=float, default=3600)
    ap.add_argument("--tag", type=str, default="V")
    ap.add_argument("--random", action="store_true")
    args = ap.parse_args()
    n = 51
    sizes = sorted(int(x) for x in args.blocks.split(","))
    pubA = np.array(json.load(open("published.json"))["matrix"])
    rng = np.random.default_rng(args.seed)
    if args.random:
        A0 = rng.choice([-1, 1], size=(n, n))
    else:
        A0 = pubA.copy()
        for _ in range(60):
            r = rng.integers(n)
            if rng.random() < 0.5:
                c1, c2 = rng.choice(n, size=2, replace=False)
                A0[r, c1] *= -1; A0[r, c2] *= -1
            else:
                A0[r, rng.integers(n)] *= -1
    A, assign, E, it = solve(n, sizes, args.seed, args.seconds, A0, args.tag)
    print(f"[{args.tag}] DONE sizes={sizes} E={E} it={it}", flush=True)
```
