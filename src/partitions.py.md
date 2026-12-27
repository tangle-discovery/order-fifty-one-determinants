# partitions.py — square-partition enumeration for order 51

```python
"""Enumerate partitions of 51 whose Ehlicit block Gram has perfect-square determinant
(necessary for a +/-1 realization) and bound above the published record."""
import math
from fractions import Fraction

def bound(n, parts):
    detB = (n-3)**(n-len(parts))
    t = Fraction(0)
    for s in parts:
        detB *= (n-3+4*s)
        t += Fraction(s, n-3+4*s)
    if 1-t <= 0: return None
    return Fraction(detB)*(1-t)

def is_sq(fr):
    return math.isqrt(fr.numerator)**2==fr.numerator and math.isqrt(fr.denominator)**2==fr.denominator

def gen_partitions(n, k, minv=1):
    if k==1:
        yield [n]; return
    for first in range(minv, n-k+2):
        for rest in gen_partitions(n-first, k-1, first):
            yield [first]+rest

D0=21749834765120955957570033487096215609802752
rec=math.log10(D0)
res=[]
for k in range(2,12):
    for p in gen_partitions(51,k):
        v=bound(51,p)
        if v is None or v<=0: continue
        val=0.5*math.log10(float(v))
        if is_sq(v) and val>rec:
            res.append((val,tuple(sorted(p))))
seen={}
for v,p in res:
    if p not in seen or v>seen[p]: seen[p]=v
res=sorted(((v,p) for p,v in seen.items()), reverse=True)
print("unique square partitions above record:", len(res))
for v,p in res: print(f"{v:.9f}", p)
```

Output (top): 102 partitions; best (6,6,6,6,7,9,11) 43.357110650; (3,6,10,10,10,12) 43.354970210; (2,2,2,3,8,8,8,8,10) 43.354588580; (9,9,9,12,12) 43.353250229.
