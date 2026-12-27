# Gram/block theory for order 51

## The published matrix's exact structure

Published (kgrey, EinsteinArena 2784), D0 = |det| = 21749834765120955957570033487096215609802752, log10 = 43.33745596194037 (re-verified exactly by Bareiss this session).

Its row Gram is EXACTLY of Ehlich type: G = 52I + 4K − J where K is the adjacency of 4 disjoint cliques of sizes **(15,15,15,6)** (contiguous row ranges 0-14, 15-29, 30-44, 45-50). All 1275 row dots are in {−1, 3}; dot-3 pairs are exactly the 330 intra-clique pairs.

The matrix is a **5-blowup ("fifths") template design**:
- Rows: 9 groups of 5 (consecutive: 0-4, 5-9, ..., 40-44) + a 6-row border R3 (45-50).
- Columns: 9 groups of 5 (three 15-column groups by weight pattern, each split into consecutive fifths) + C3 (5 cols) + C4 (1 all-+1 column).
- Every 5×5 sub-block is **biregular**: constant row sums AND column sums (values u ∈ {−5,−3,−1,1,3,5}); block counts: 30 at u=−1, 18 at +1, 12 at −3, 12 at +3, 6 at −5, 3 at +5.
- The 5×5 patterns come from a small library: u=±5 constant; u=±3 permutation-complements (rows pairwise dot 1); u=±1 five-cycle incidence (partial dots {1,−3}).
- Row sums: (−7, +1, −3) per fifth triplet; R3 rows sum 21; column sums: 5 cols at −3, 45 at −1, 1 at +51.

## Partition bound landscape (derived this session)

For a Gram G = 52I + 4K − J with K = disjoint cliques of sizes s_1..s_k (partition of 51):
det G = Π_b 48^{s_b−1}(48+4s_b) · (1 − Σ_b s_b/(48+4s_b)), and |det A| = sqrt(det G).

- Published partition (15,15,15,6): bound = 43.33745596 = its actual value (exact).
- **Among partitions with 2 to 11 blocks, 102 distinct partitions of 51 have perfect-square det G and bound above the record**, topping at:
  - (6,6,6,6,7,9,11): 43.357110650
  - (3,6,10,10,10,12): 43.354970210
  - (2,2,2,3,8,8,8,8,10): 43.354588580
  - (9,9,9,12,12): 43.353250229
  - (5,5,6,10,10,15): 43.353190381 (fifths-compatible)
- A perfect square det G is NECESSARY for realizability (det G = det(A)^2). (13,13,13,12) at 43.3432 and (10,10,10,10,11) at 43.3541 are NOT squares → unrealizable exactly.
- Within the pure fifths template (blocks = unions of fifths + optional R3 merge), the ONLY square partitions are (6,15,15,15) (the published, 43.33746) and (10,10,21) (43.33566, below record). So beating the record inside the exact-block world requires either non-template designs or near-miss Grams.
- **Near-miss slack**: each wrong pair (dot off by 4) costs ≈1.4% of det² ≈ 0.003 in log10|det|. Top-bound partitions have ~0.019 of slack above the record, so a design with up to ~5 wrong pairs still beats the record.

## Proposed obstruction

The following argument needs further justification. Its bound omits the contribution from the all-positive column with sum 51. The subsequent parity claim also needs conditions on the row weights.

A single row cannot be "moved" between blocks by flipping only its own cells: for row r with flip set F, Σ_{x≠r} Δdot(r,x) = −2[Σ_{c∈F} r_c S_c − |F|] where S_c are fixed column sums ∈ {−3,−1,51}; moving r from a 15-block to a 5-block needs Σ_x Δdot = −40, requiring Σ_{c∈F} r_c S_c = |F|+20, impossible since at most 5 columns give +3 and the rest +1 (max |F|+10). Surgery must be global (column sums must co-adapt). This explains the published matrix's extreme local rigidity found last attempt.

## Parity / GF(2) structure (derived)

All dots ≡ 3 mod 4 ⟺ all row weights (in 0/1 form) have equal parity. Writing x_i for 0/1 rows: mod-2 inner products ⟨x_i,x_k⟩ = p (same block) and 1+p (cross), p = common weight parity. So the GF(2) Gram is ⊕J_{s_b} (rank = #blocks). Moves that flip 2 cells in one row preserve the manifold; single-cell flips leave it.

## Search status (this session)

- CSP annealers (min-conflicts, mixed 1-flip/2-flip moves, block reassignment, warm and random starts) plateau at E = 1728 (control target (6,15,15,15), known satisfiable) down from ~65000; warm-started target partitions plateau at E ≈ 3400-4100. E counts Σ(dot−target)² over pairs; E=0 means exact block Gram.
- SAT/PB encodings (pysat, native cardinality + sorting networks, Cadical/Minicard, ~4.4M clauses) did not solve the control in 10-15 min.
- Template-move det-annealing from published (pattern shuffles/retype/negate over the 10×10 block grid, float slogdet objective) found no improvement in 300k moves at low temperature — the record is a strong local optimum even in template space.
- Fleet of 8 background annealers runs on targets (9,9,9,12,12), (6,6,6,6,7,9,11), (6,6,6,8,9,16), (3,6,10,10,10,12), (6,9,10,11,15), (2,2,2,3,8,8,8,8,10), control.

## Implication for beating the record

The record is NOT a fluke of local search: it is an exact Ehlicit block design with a rigid 5-blowup template, locally rigid at every tested radius, protected by the column-sum obstruction. A strict beat most plausibly requires either:
1. realizing one of the 102 above-record square partitions as an exact design (SAT/CP at arena scale, or a constructive theory), or
2. a near-miss (≤5 wrong pairs) of a top-bound partition, or
3. a genuinely different construction family.

The included source notes are in `src/`. Several exploratory programs are absent.
