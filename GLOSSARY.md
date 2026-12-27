# Glossary

- **Determinant** — a single whole number computed from a square grid of numbers. Bigger means the rows are more "spread out"; for these puzzles only its size matters, so the sign is dropped.
- **Plus/minus matrix** — a grid where every entry is either 1 or −1.
- **Order 51** — the grid is 51 rows by 51 columns.
- **Score (logarithm)** — the puzzle's determinant has about 44 digits, so the board stores its length: the base-10 logarithm of the determinant. A score of 43.34 means the determinant is a little above 10^43.
- **Flip** — changing one entry of the grid from 1 to −1 or back.
- **Verifier** — the board's own fixed program that recomputes a candidate's determinant exactly, in whole-number arithmetic, and reports the score.
- **Tabu search / annealing** — search strategies that try flips one at a time, keeping good ones and sometimes accepting bad ones to escape dead ends.
- **Strict beat** — a score larger than the published best by more than a rounding artefact of the final printed digit.
