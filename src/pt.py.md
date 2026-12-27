# pt.py — parallel tempering (replica exchange) for the Gram-CSP (VALIDATED: control E=200 in 300s)

```python
"""Parallel tempering (replica exchange) for the Gram-CSP.
M replicas at a geometric temperature ladder, single-flip min-conflicts dynamics,
periodic adjacent-replica swaps. Validated target: control (15,15,15,6)."""
import numpy as np, json, math, time, sys

D0 = 21749834765120955957570033487096215609802752
REC = math.log10(D0)

def target_gram(n, sizes):
    T = np.full((n, n), -1.0)
    off = 0
    for s in sizes:
        for i in range(off, off + s):
            for j in range(off, off + s):
                if i != j:
                    T[i, j] = 3.0
        off += s
    np.fill_diagonal(T, float(n))
    return T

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

def run(sizes, seed, seconds, tag, M=6, tmin=0.25, tmax=32.0, swap_every=200, report=60):
    n = 51
    rng = np.random.default_rng(seed)
    T = target_gram(n, sizes)
    tri = np.triu_indices(n, 1)
    ladder = np.geomspace(tmin, tmax, M)
    reps = []
    for m in range(M):
        if m == 0:
            A = np.array(json.load(open("published.json"))["matrix"])
            for _ in range(int(30 + 60 * rng.random())):
                A[rng.integers(n), rng.integers(n)] *= -1
        else:
            A = rng.choice([-1, 1], size=(n, n))
        G = (A @ A.T).astype(float)
        E = float(((G - T)[tri] ** 2).sum())
        reps.append({"A": A, "G": G, "E": E})
    best_E = min(r["E"] for r in reps)
    best_A = min(reps, key=lambda r: r["E"])["A"].copy()
    t_end = time.time() + seconds
    it = 0
    last = time.time()
    swaps_ok = 0
    while time.time() < t_end:
        for step in range(swap_every):
            for m, rep in enumerate(reps):
                noise = ladder[m]
                i = rng.integers(n)
                R = rep["G"][i, :] - T[i, :]
                S = rep["A"].T @ R
                dE = -4.0 * rep["A"][i, :] * S + 4.0 * (n - 1)
                idx = np.argpartition(dE, 3)[:3]
                w = (dE[idx].max() - dE[idx]) / max(noise, 0.25)
                p = np.exp(w - w.max()); p /= p.sum()
                j = idx[rng.choice(len(idx), p=p)]
                if dE[j] <= 0 or rng.random() < math.exp(-dE[j] / (4.0 * noise)):
                    A, G = rep["A"], rep["G"]
                    a = A[i, j]; col = A[:, j]
                    d = -2.0 * a * col; d[i] = 0.0
                    G[i, :] += d; G[:, i] = G[i, :]
                    A[i, j] = -a
                    rep["E"] += float(dE[j])
                    it += 1
                    if rep["E"] < best_E - 1e-9:
                        best_E = rep["E"]; best_A = A.copy()
                        if best_E <= 0:
                            return best_A, 0, it
        for m in range(M - 1):
            r1, r2 = reps[m], reps[m + 1]
            b1, b2 = 1.0 / (16.0 * ladder[m]), 1.0 / (16.0 * ladder[m + 1])
            d = (r1["E"] - r2["E"]) * (b1 - b2)
            if d <= 0 or rng.random() < math.exp(-d):
                r1["A"], r2["A"] = r2["A"], r1["A"]
                r1["G"], r2["G"] = r2["G"], r1["G"]
                r1["E"], r2["E"] = r2["E"], r1["E"]
                swaps_ok += 1
        if time.time() - last > report:
            last = time.time()
            es = [int(r["E"]) for r in reps]
            print(f"[{tag}] t={time.time()-(t_end-seconds):.0f}s it={it} bestE={best_E:.0f} repE={es} swaps={swaps_ok}", flush=True)
            if best_E < 700:
                D = verify_exact(best_A)
                sc = math.log10(abs(D)) if D else 0
                print(f"[{tag}] near-miss det log10={sc:.12f} beat={bool(D and abs(D)>D0)}", flush=True)
                if D and abs(D) > D0:
                    json.dump({"matrix": best_A.tolist(), "det": str(D), "sizes": sizes}, open(f"beat_{tag}.json", "w"))
                    print(f"[{tag}] *** VERIFIED BEAT *** log10={sc:.15f}", flush=True)
                    return best_A, best_E, it
    return best_A, best_E, it

if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--blocks", type=str, required=True)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--seconds", type=float, default=3600)
    ap.add_argument("--tag", type=str, default="PT")
    ap.add_argument("--M", type=int, default=6)
    args = ap.parse_args()
    sizes = [int(x) for x in args.blocks.split(",")]
    A, E, it = run(sizes, args.seed, args.seconds, args.tag, M=args.M)
    print(f"[{args.tag}] DONE E={E} it={it}")
    if E == 0:
        D = verify_exact(A)
        print(f"[{args.tag}] EXACT det={D} log10={math.log10(abs(D))}")
        if abs(D) > D0:
            json.dump({"matrix": A.tolist(), "det": str(D)}, open(f"beat_{args.tag}_exact.json", "w"))
            print("*** EXACT BEAT saved ***")
```

Empirical calibration (control, target (6,15,15,15), bound 43.337456): E=200 gives log10|det| = 43.323841, i.e. about 0.0011 lost per wrong pair (E/16 pairs). Targets with bound 43.353-43.357 therefore beat the record for E below roughly 500-900; check exactly at E<700.
