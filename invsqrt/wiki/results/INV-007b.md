# INV-007b — certified adaptive Chebyshev partition

[Central index](../../RESULTS_INDEX.md) · [Code](../../adaptive_cheb.py) · [INV-006b](INV-006b.md)

**Classification:** certified classical datapath; no gate-count or official score claim.

Use local segment center A=2^(k+1)+2i+1, rho=1/A instead of a uniform worst-case rho. The relative approximation remainder from INV-006b is bounded by

(1+rho)[b_(d+1) rho^(d+1)/2^d + b_(d+2) rho^(d+2)/(1-rho)],

where b_j=binom(2j,j)/4^j. For nearest coefficient and Horner rounding, the absolute rounding budget is (2d+1)/2^(B+1). Multiply by an exact rational upper enclosure of sqrt(2^p*(1+(i+1)/2^k)) to convert it to relative error. Split a dyadic segment only when the sum of those two bounds exceeds 0.9*2^-24. This greedy recursion minimizes the number of leaves for the specified sufficient acceptance test (not necessarily for the actual error).

| degree | B | rows | worst certified ratio | observed ratio |
|---|---:|---:|---:|---:|
|2|28|127|0.883805|0.772163|
|3|28|33|0.835769|0.632427|
|4|28|16|0.790705|0.415106|
|5|29|10|0.586939|0.359240|
|6|28|8|0.814313|0.428632|

All 15 combinations d=2..6 and B=28..30 passed the exact rational bound and numerical full-domain test on 3,133,452 inputs. For cubic B=28, uniform INV-006b uses 64 rows even at tolerance ratio 1; adaptive construction needs 33 with stricter 0.9 margin. The classical test expands leaves to a uniform index for speed; actual variable-length lookup costs are not measured.

Reproduce: python invsqrt/adaptive_cheb.py. Inspired by certified block pruning in the [Pääkkönen register-28 review](https://github.com/alchemist2014/msequence-exhaustive-windows/blob/82662146fea4f71e32917b6c732f99fa6620db51/verification/register-review.md), not a direct application of the discrepancy theorem.
