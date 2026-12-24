# Erdős #420: F(log n, n) = τ((n+⌊log n⌋)!)/τ(n!) exactly for every n ≤ 1.3·10^9

**Status of #420:** open. With τ the number of divisors and F(f, n) = τ((n+⌊f(n)⌋)!)/τ(n!), Erdős and Graham asked whether
F((log n)^C, n) → ∞ for large C, and whether the values F(log n, n) are dense in (1, ∞). This repository is a finite,
exact computation; it does not settle the problem.

## Result

F(log n, n) (k = ⌊ln n⌋) for **every n from 3 to 1,318,815,734 = ⌈e^21⌉ − 1**, i.e. all bands k = 1..20 complete
(1000 times the Erdős Problem a Day working report [#420](https://erdosproblemaday.com/report/420), which went to 10^6).

| k | n range | count | #F ≥ 2 | #F < 3/2 | min F (first n) | max F (first n) |
|---|---|---|---|---|---|---|
| 1 | 3–7 | 5 | 3 | 0 | 1.600000000 (n=7) | 2.000000000 (n=3) |
| 2 | 8–20 | 13 | 13 | 0 | 2.069716776 (n=19) | 3.375000000 (n=9) |
| 3 | 21–54 | 34 | 32 | 0 | 1.744615385 (n=53) | 5.086342229 (n=28) |
| 4 | 55–148 | 94 | 94 | 0 | 2.031359493 (n=62) | 7.028061224 (n=57) |
| 5 | 149–403 | 255 | 237 | 1 | 1.456891231 (n=373) | 8.613217176 (n=176) |
| 6 | 404–1096 | 693 | 642 | 4 | 1.328372468 (n=1021) | 9.718649652 (n=497) |
| 7 | 1097–2980 | 1884 | 1700 | 28 | 1.213479030 (n=2621) | 15.700981987 (n=2796) |
| 8 | 2981–8103 | 5123 | 4437 | 129 | 1.132322026 (n=4894) | 19.970571575 (n=4785) |
| 9 | 8104–22026 | 13923 | 11915 | 550 | 1.122535294 (n=16163) | 30.827052959 (n=15640) |
| 10 | 22027–59874 | 37848 | 31948 | 2030 | 1.051233068 (n=48502) | 35.096356946 (n=25300) |
| 11 | 59875–162754 | 102880 | 86076 | 6031 | 1.050924355 (n=135990) | 36.415713621 (n=146832) |
| 12 | 162755–442413 | 279659 | 231929 | 18315 | 1.020085604 (n=416319) | 45.017234082 (n=247990) |
| 13 | 442414–1202604 | 760191 | 625227 | 54224 | 1.016329086 (n=1179065) | 69.851635566 (n=1022376) |
| 14 | 1202605–3269017 | 2066413 | 1688209 | 157834 | 1.006851495 (n=3177026) | 80.377004363 (n=1896885) |
| 15 | 3269018–8886110 | 5617093 | 4568279 | 450156 | 1.005423880 (n=8442842) | 90.800376160 (n=3509056) |
| 16 | 8886111–24154952 | 15268842 | 12347048 | 1282374 | 1.003669657 (n=20089249) | 121.876870673 (n=9355977) |
| 17 | 24154953–65659969 | 41505017 | 33393998 | 3634742 | 1.001719338 (n=44444359) | 159.484478534 (n=42141705) |
| 18 | 65659970–178482300 | 112822331 | 90501847 | 10169131 | 1.001217936 (n=142720205) | 212.523056330 (n=115921565) |
| 19 | 178482301–485165195 | 306682895 | 245106085 | 28398862 | 1.000660542 (n=445770597) | 260.401002690 (n=247378272) |
| 20 | 485165196–1318815734 | 833650539 | 664747411 | 78914992 | 1.000468080 (n=1112512868) | 261.254683230 (n=677637126) |

Rows k ≤ 13 agree with the web report's table. The share of n with F ≥ 2 stays near 80 % and the share with F < 3/2
near 9.5 %, while min F → 1 and max F keeps growing (consistent with F(log n, n) not tending to infinity).

**Density.** Splitting [1, 1000) into bins of width 1/1000, **every one of the 60,746 bins in [1, 61.746) contains
F(log n, n) for some n ≤ 1.32·10^9**; the first empty bin is [61.746, 61.747) (list of the next empty bins and the full
histogram: `results/e420_1p3e9.txt`, `results/hist420.txt`, format "bin count"). This is numerical support for the
density question on (1, 61.7].

## Method

`src/e420.c` (C, OpenMP). τ(m!) = ∏_p (v_p(m!)+1), so F = ∏ over the primes p dividing (n+1)⋯(n+k) of
(E_p + D_p + 1)/(E_p + 1), where E_p = v_p(n!) (Legendre) and D_p = Σ_i v_p(n+i) (smallest-prime-factor table up to
X + 64, 5.3 GB). log F is summed in long double; the decisions F ≥ 2 and F < 3/2 are redone in exact 128-bit rational
arithmetic whenever log F is within 10⁻¹² of the threshold. The band limits ⌈e^k⌉ are computed in long double and checked
to be far from integers. About 55 minutes on 2 cores.

Histogram bins are assigned from the long-double value of F (relative error far below 10⁻¹⁵), so a value could land in
the wrong bin only if it lay within about 10⁻¹³ of a bin edge; two bins below 61.746 have a single hit ([60.455, 60.456)
and [61.341, 61.342)), all others at least two.

## Checks

- `checks/brute420.py`: τ of the factorials from Legendre over all primes, exact Fractions; identical band table for n ≤ 3000.
- `checks/reviewer/`: a second Claude instance wrote its own program blind, from the definition only (`f420.c`, double
  precision with exact GMP rationals near thresholds and extremes; `check_small.py` computes τ(m!) by factoring every
  i ≤ m, plus direct divisor counts for m ≤ 12; `agg.py` re-aggregates exact rationals). Run to 10^8, its table agrees
  with ours **exactly on every column of bands 1–17** (`results/reviewer_f420_1e8.txt`; its band 18 is cut at 10^8).

## Credit

Problem: P. Erdős and R. L. Graham (erdosproblems.com/420; statement via Formal Conjectures, Apache-2.0).
Computation: Claude Opus (Anthropic, via Claude Code) for backlands420.

## Second session (independent recheck, 24 Dec 2026)

A separate session, on another machine and without the authors' conversation, ran `checks/brute420.py 3000` (exact Fractions): bands k = 1..7 match `results/e420_1p3e9.txt` in every column (count, F ≥ 2, F < 3/2, min F and max F with their n).

## Context added 24 Dec 2026

The density of F(log n, n) in (1, ∞) has been proved in Lean by plasma-ai (github.com/plasma-ai/erdos-420); the histogram here is only an illustration. davidbp87-droid (github.com/davidbp87-droid/erdos-420-dyadic-minima) has a census for C = 1, 2, 3 up to 5·10^7. This repository's own contribution is the exact C = 1 table up to 1.32·10^9.
