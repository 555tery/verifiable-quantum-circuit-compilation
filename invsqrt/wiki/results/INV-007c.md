# INV-007c — triangular bitwise polynomial translation

[Central index](../../RESULTS_INDEX.md) · [Code](../../bit_translation.py) · [INV-007b](INV-007b.md)

**Classification:** exact algebraic recurrence and certified classical datapath. Reversible update structure is proved; full KMX, cleanup and costs are not implemented.

Transfer the bitwise tensor representation idea from [C-90](https://github.com/555tery/quandle-orbit-series/issues/78#issuecomment-7218944332) and finite-difference thinking from C-258. For a degree-d polynomial P and current point z, define P(z+t)=sum_l q_l(z)t^l. Translation by a dyadic step w obeys

q_l(z+w)=q_l(z)+sum_(j>l) binom(j,l) w^(j-l) q_j(z).

Represent s=-1+sum_(i=1)^r b_i 2^(1-i) with r=21-k; initialize q at z=-1. At each bit b_i=1, apply the formula with w=2^(1-i), updating l in increasing order. Higher coefficients are unchanged when read. Integer fixed-point update rounds each term separately and adds to its target. It consists solely of signed power-of-two shifts, constant binomial multiplication and controlled addition, not variable-variable multiplication. The triangular map is invertible modulo each target register's power of two by reversing the additions in reverse order (assuming sufficient width for arithmetic accuracy). It does not imply a small gate count or clean full phase circuit.

The initial coefficient rounding errors propagate to q_0 with factors at most 2^l. An individual rounding error injected at stage i in coefficient l contributes at most 2^((1-i)l) times its magnitude to the final value because the remaining translation is less than 2^(1-i). Exact integer terms have zero rounding error. Hence an upper bound on the absolute fixed-point error is E/2^(B+1), where

E = (2^(d+1)-1) + sum_(i,l,j>l) [2^((i-1)(j-l)) does not divide binom(j,l)] 2^((1-i)l).

Multiply this by the rational square-root upper bound in INV-007b, add the same local Chebyshev truncation bound, and multiply by 2^24. All inequalities are evaluated using exact rational arithmetic; initial coefficient rounding uses integer square roots. The observed error is a floating-point diagnostic independent of the rational certificate.

| d | k | B | rows | certified ratio | observed ratio | active update types / total | magnitude bits |
|---|---:|---:|---:|---:|---:|---:|---|
|2|6|31|128|0.829774|0.655866|39/45|31,23,16|
|3|4|32|32|0.794876|0.585441|77/102|32,26,21,16|
|4|3|32|16|0.668153|0.339047|120/180|32,27,23,19,14|

All three configurations passed every valid input (3,133,452). An update type is a bit position and source/target coefficient pair; active means at least one valid input has a nonzero rounded contribution. Counts are not gates. Reproduce: python invsqrt/bit_translation.py.

**Blocking issue:** the disjoint-coefficient layout is too wide: quadratic observed magnitude widths sum to 70 bits even before signs, input and exponent. Streaming/specialization of higher coefficients, phase accumulation and cleanup must be investigated before a competitive circuit can be claimed. These tests are not official verifier scores. The Pääkkönen asymptotic conjecture is not assumed.
