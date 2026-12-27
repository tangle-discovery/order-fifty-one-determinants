# climb4.py — iterated steepest ascent over k-flips within one row/column

```python
"""Iterated steepest ascent over k-flips within single rows (k=3..6), exact."""
import json, math, os, sys, time
from itertools import combinations
from core import adjugate, det_bareiss

def sweep_rows_k(A, adj, D, n, k, ks=(4,), bycol=False):
    best = None; bfl = None
    if bycol:
        adjT = [[adj[c][r] for c in range(n)] for r in range(n)]
        AT = [[A[c][r] for c in range(n)] for r in range(n)]
        return sweep_rows_k(AT, adjT, D, n, k)
    for i in range(n):
        ai = A[i]
        col = [adj[j][i] for j in range(n)]
        for J in combinations(range(n), k):
            w = [-2*ai[j] for j in J]
            B = [[col[J[Jr]]*w[t] for t in range(k)] for Jr in range(k)]
            for d in range(k): B[d][d] += D
            q, r = divmod(det_bareiss(B, k), D**(k-1))
            if r == 0 and abs(q) > D and (best is None or abs(q) > best):
                best = abs(q); bfl = [(i, j) for j in J]
    return best, bfl

def climb4(A, ks=(4,), maxit=200, log=print):
    A = [r[:] for r in A]
    n = len(A)
    D, adj = adjugate(A, n)
    if D < 0:
        A[0] = [-x for x in A[0]]; D, adj = adjugate(A, n)
    D0 = D
    for it in range(1, maxit+1):
        best = None; bfl = None
        for k in ks:
            b, fl = sweep_rows_k(A, adj, D, n, k)
            if b is not None and (best is None or b > best):
                best, bfl = b, fl
        if best is None:
            log("optimum for ks=%s at log10 %.17g" % (ks, math.log10(D)))
            return A, D, D0
        for (i, j) in bfl:
            A[i][j] = -A[i][j]
        Dn, adj = adjugate(A, n)
        assert abs(Dn) == best, (Dn, best)
        if Dn < 0:
            A[0] = [-x for x in A[0]]
            Dn, adj = adjugate(A, n)
            assert Dn == best
        D = Dn
        log("iter %d: log10 %.17g (+%.3g)" % (it, math.log10(D), math.log10(D)-math.log10(D0)))
    return A, D, D0
```

Note: the `col[J[Jr]]` index chain matters; `col[Jr]` was the indexing bug that produced phantom improvements on 2026-11-16 and was fixed the same night.
