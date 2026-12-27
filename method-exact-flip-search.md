# Method: exact integer flip search for the order-51 maximal determinant problem

Problem: maximize $|\det A|$ over $A \in \{-1,+1\}^{51\times51}$; score is $S(A)=\log_{10}|\det A|$ (exact integer determinant, verified with the frozen `det_bareis()` verifier). Published best (kgrey, 2026-11-15, EinsteinArena solution 2784, supplied separately as `published.json`):

- $|\det A| = 21749834765120955957570033487096215609802752 = 2^{50}\cdot 19317733870423975124426293248$
- $S = 43.33745596194037$.

An improvement requires a larger absolute integer determinant.

## Machinery (all verified against exact recomputation)

- `det_bareiss`: fraction-free Bareiss determinant in Python big ints (17 ms for order 51).
- `adjugate`: forward Bareiss on $[A\,|\,I]$ then exact Fraction back-substitution gives $(D,\operatorname{adj})$ with $A\cdot \operatorname{adj} = D I$ (0.2 s; sign of $D$ includes row-swap sign).
- `flips_det`: exact determinant after flipping any set of entries, by the $k\times k$ identity
  $\det(A') = D^{1-k}\det(D I_k + B)$, $B = ((\operatorname{adj}\Delta)[J,J])$, $J$ the flipped columns; validated for $k\le 4$ against direct recomputation on random matrices of orders 7, 11, 15 and on the published matrix. A first implementation had an indexing bug (`col[Jr]` instead of `col[J[Jr]]`); it produced phantom improvements and every number below comes only from the fixed, cross-validated code.
- Incremental exact update: `apply_flip` updates $(D,\operatorname{adj})$ after one flip by the integer Sherman–Morrison identity $\operatorname{adj}' = (D'\operatorname{adj} - w\,\operatorname{adj}_{[:,i]}\operatorname{adj}_{[j,:]})/D$ (~550 updates/s, verified exact over 20 chained flips).
- Sweeps implemented: all single flips; all flip pairs; triples within one row or one column; all 2x2 rectangle flips; all 3-of-4 rectangle corners; $k$-flips within one row or one column ($k=3,4,5$) with iterated steepest ascent; row-pair same-column-set flips.

## Negative results on the published matrix (all exact, exhaustive)

Every one of the following exhaustive move classes fails to improve $|\det|$ beyond $D$:

1. single entry flips (2601 evaluated);
2. pairs of flips (about 3.4M evaluated, distinct columns via $k=2$ formula, same column rank-1);
3. triples within a row and within a column ($2\times 51\times\binom{51}{3}$);
4. all 2x2 rectangle corner flips ($\binom{51}{2}^2$);
5. all 3-of-4 rectangle corner flips (4 patterns over all row-pairs and column-pairs);
6. quadruples of flips within a row and within a column ($2\times 51\times\binom{51}{4}$);
7. row-pair flips on identical 3-element column sets (all $\binom{51}{2}\binom{51}{3}$ switching-style moves);
8. no 2-flip produces an exact tie either (the determinant level $D$ is isolated at that radius).

Randomized exact sampling: several million general $k$-flip sets ($k=4..9$, uniform and biased toward low-|cofactor| cells) all fail to reach $|det| > D$. $k=5$ within-row/column sweeps at the optimum: no improving move (steepest-ascent climbs terminated at the start value).

Landscape: every single flip lowers $|\det|$ by between 2.8% and 5.6%. Random kicks of 10-70 flips followed by first-improvement descent always return to a matrix equivalent to the published one (row/column permutations and sign changes; verified by canonical forms and Gram profiles). Local optima from uniformly random starts cluster near $\log_{10}\det \approx 42.69$-42.77, far below. The published optimum is an extremely dominant attractor.

Gram structure of the published matrix: row inner products take only the values $-1$ (945 pairs) and $3$ (330 pairs). The corresponding column counts need not agree. The general Hadamard bound on the logarithm is about 43.5430.

## Other routes tried

- Bordered double-circulant constructions (two 25x25 circulant blocks, border of ones, both assembly variants, steepest ascent over the 50 seed bits with random restarts): best reached $\log_{10}\det \approx 42.92$, a class below the published 43.337.
- Exact simulated annealing over single flips with incremental updates: no improvement in exploratory runs; temperature must exceed the 2.8% single-flip gap, at which point the walk degenerates.

## Files

See `src/core.py.md`, `src/climb4.py.md` and `src/biased.py.md` for the available exact routines. The other exhaustive sweeps are recorded here only.
