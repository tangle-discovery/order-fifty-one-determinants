# biased.py — randomized exact multi-flip sampler (uniform and low-cofactor-biased)

```python
"""Biased multi-flip sampler: flips concentrated on low-|cofactor| cells."""
import sys, json, math, os, random, time
from core import adjugate, det_bareiss, flips_det

D0 = 21749834765120955957570033487096215609802752

def main(seed, minutes):
    rng = random.Random(seed)
    A = json.load(open('published.json'))["matrix"]
    n = 51
    D, adj = adjugate(A, n)
    if D < 0:
        A[0] = [-x for x in A[0]]; D, adj = adjugate(A, n)
    cells = [(i, j) for i in range(n) for j in range(n)]
    mags = sorted(cells, key=lambda c: abs(adj[c[1]][c[0]]))
    low = mags[:400]
    t_end = time.time() + minutes*60
    cnt = 0
    while time.time() < t_end:
        for _ in range(2000):
            k = rng.choice((4, 4, 5, 5, 6, 6, 7))
            pool = low if rng.random() < 0.75 else cells
            fl = rng.sample(pool, min(k, len(pool)))
            v = flips_det(A, adj, D, fl)
            if v is not None and abs(v) > D0:
                A2 = [r[:] for r in A]
                for (i, j) in fl: A2[i][j] = -A2[i][j]
                Dv = abs(det_bareiss(A2, n))
                if Dv == abs(v):
                    fn = "bias_%s_%d.json" % (seed, cnt)
                    json.dump({"matrix": A2, "det": str(Dv)}, open(fn, "w"))
                    print("BEAT %.17g -> %s flips %s" % (math.log10(Dv), fn, fl), flush=True)
                    return Dv
        cnt += 2000
        print("%s: %d samples, no beat" % (seed, cnt), flush=True)
    return 0
```

Result: over 6 million exact evaluations across two seeds and both pools, no flip set of size 4-7 (uniform or low-cofactor-biased) reached $|\det| > D_0$.
