# core.py — exact determinant, adjugate, flip updates

```python
"""Exact machinery: det (Bareiss), adjugate (augmented Bareiss + Fraction back-sub),
exact flip updates. All integer."""
import math
from fractions import Fraction

def det_bareiss(M, n):
    sign = 1; prev = 1
    for k in range(n-1):
        if M[k][k] == 0:
            for i in range(k+1, n):
                if M[i][k] != 0:
                    M[k], M[i] = M[i], M[k]; sign = -sign; break
            else:
                return 0
        pivot = M[k][k]; Mk = M[k]
        for i in range(k+1, n):
            Mi = M[i]; mik = Mi[k]
            if mik:
                for j in range(k+1, n):
                    Mi[j] = (Mi[j]*pivot - mik*Mk[j]) // prev
            elif prev != pivot:
                for j in range(k+1, n):
                    Mi[j] = (Mi[j]*pivot) // prev
            Mi[k] = 0
        prev = pivot
    return sign*M[n-1][n-1]

def adjugate(A, n):
    """Return (D, adj): A @ adj = D*I, ints."""
    m = 2*n
    B = [A[i][:] + [1 if i == j else 0 for j in range(n)] for i in range(n)]
    prev = 1; sgn = 1
    for k in range(n-1):
        if B[k][k] == 0:
            for i in range(k+1, n):
                if B[i][k] != 0:
                    B[k], B[i] = B[i], B[k]; sgn = -sgn
                    break
            else:
                raise ValueError("singular")
        pivot = B[k][k]; Bk = B[k]
        for i in range(k+1, n):
            Bi = B[i]; bik = Bi[k]
            if bik:
                for j in range(k+1, m):
                    Bi[j] = (Bi[j]*pivot - bik*Bk[j]) // prev
            elif prev != pivot:
                for j in range(k+1, m):
                    Bi[j] = (Bi[j]*pivot) // prev
            Bi[k] = 0
        prev = pivot
    D = sgn*B[n-1][n-1]
    adj = [[0]*n for _ in range(n)]
    Fr = Fraction
    for col in range(n):
        x = [None]*n
        for i in range(n-1, -1, -1):
            s = Fr(B[i][n+col]); Ui = B[i]
            for j in range(i+1, n):
                if Ui[j] and x[j] is not None:
                    s -= Ui[j]*x[j]
            x[i] = s / Ui[i]
        for i in range(n):
            v = x[i]*D
            if v.denominator != 1:
                raise ValueError("non-integer adjugate entry")
            adj[i][col] = v.numerator
    return D, adj

def verify_adj(A, n, D, adj):
    for i in range(n):
        for j in range(n):
            s = sum(A[i][k]*adj[k][j] for k in range(n))
            if s != (D if i == j else 0):
                return False
    return True

def flips_det(A, adj, D, flips):
    """Exact det after flipping entries `flips` (list of (i,j)). None on failure."""
    cols = sorted({j for _, j in flips})
    k = len(cols)
    if k == 0:
        return D
    colidx = {c: t for t, c in enumerate(cols)}
    B = [[0]*k for _ in range(k)]
    for (i, j) in flips:
        t = colidx[j]; w = -2*A[i][j]
        for r in range(k):
            B[r][t] += adj[cols[r]][i]*w
    M = [[B[r][c] + (D if r == c else 0) for c in range(k)] for r in range(k)]
    det = det_bareiss(M, k) if k > 1 else M[0][0]
    q, rem = divmod(det, D**(k-1))
    if rem:
        return None
    return q
```
