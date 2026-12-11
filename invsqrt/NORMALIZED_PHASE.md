# Normalized fixed-point polynomial phase — 2026-12-11

## Exact construction

For integer x>=1, j=floor(log2(x)), y=x*2^(21-j), u=y/2^21 in [1,2), p=j mod 2. Then f(x)=2^(-floor(j/2))*g_p(u), where g_p(u)=2^(-p/2)/sqrt(u).

Use k high fractional bits to select segment i and r=21-k low bits. Its center is A/2^(k+1), A=2^(k+1)+2i+1, and s=(low-2^(r-1))/2^(r-1), |s|<=1. Thus g_p(u)=sqrt(2^(k+1)/(A*2^p))*(1+s/A)^(-1/2).

The signed degree-l Taylor coefficient is (-1)^l binom(2l,l)/4^l * sqrt(2^(k+1)/(A*2^p))/A^l. Its B-bit fixed-point magnitude is exactly floor(sqrt((2^B binom(2l,l))^2*2^(k+1)/(16^l*A^(2l+1)*2^p))), computed by integer square root of the integer quotient. No floating-point coefficient construction.

Let rho=1/(2^(k+1)+1), h=d+1. Relative Taylor remainder is at most binom(2h,h)/4^h * rho^h*(1+rho)/(1-rho), using the decreasing absolute binomial coefficients and sqrt(1+z)<=1+rho for |z|<=rho. Coefficient rounding contributes <=(d+1)*2^-B absolute error and d Horner truncations <=d*2^-B, since |s|<=1. As g_p>=1/2, a sufficient relative error bound is the Taylor remainder plus 2*(2d+1)*2^-B. The scale factor cancels from relative error.

## Heterogeneous residual precision

For the direct polynomial sum, round each signed s independently to nearest multiples of 2^-b_l, keeping full original precision when b_l=r-1. The error in the degree-l term using the quantized coefficient c_l is <= l*|c_l|*2^(-b_l-1), since both residuals lie in [-1,1]. For exact full residual the error is zero. Direct multiplication truncation adds <=d*2^-B as above. Sum these bounds, multiply by 2*2^24, and require the sum plus the previous certified tolerance ratio <=0.9. Search the finite space of b_l to minimize a deliberately nonphysical schoolbook arithmetic proxy sum_l [width(c_l)*b_l+(l-1)*b_l^2].

## Executed tests

Both Python implementations tested every valid x from 1 to 3,133,452. Coefficients and datapath use integer arithmetic; reported observed error ratios use float64. Rational analytic bounds independently certify the modeled mathematical tolerance.

| d | k | B | rows | Horner certified ratio | observed ratio |
|---:|---:|---:|---:|---:|---:|
|2|7|29|256|0.6237794|0.4042945|
|3|5|29|64|0.7025261|0.4443015|
|4|4|29|32|0.6745934|0.3088012|
|6|3|29|16|0.8221352|0.3733567|

| d | k | B | residual fractional bits per degree | full precision | proxy before | proxy after | certified ratio | observed ratio |
|---:|---:|---:|---|---:|---:|---:|---:|---:|
|2|7|30|13,9|13|611|471|0.8388673|0.5649647|
|3|5|30|15,14,8|15|1440|995|0.8860702|0.5526718|
|4|4|30|16,16,11,6|16|2576|1496|0.8410820|0.4080340|

Zero numerical failures. These are classical fixed-point datapath experiments, NOT compiled KMX or measured quantum gate reductions.

## Reversible design target

The scale can be applied by reversible alignment of a computed B-bit integer into a B+10-bit phase word (j<=21), then at most B+10 binary-weighted rotations and exact uncomputation. Conditional shifts, lookup, multiplication and cleanup still have to be implemented and counted; the width of such a straightforward word architecture is high. For example B=29 yields at most 39 phase rotations for the final phase word, but with 22 input bits, 5 explicit exponent bits and a disjoint 39-bit word this layout requires at least 66 qubits, before polynomial scratch. At public score 60127.786, Q=66 implies a total budget below 911.03 Toffoli-equivalents including rotation synthesis. A full table holding all coefficients simultaneously would be even wider (77 magnitude bits for d=3,k=5,B=29), so sequential streaming and narrow multiplication are essential. This is a design constraint for that layout, not a universal quantum lower bound or demonstrated improvement. No official verifier was run on these numerical prototypes. Novelty not audited.

Reproduce: python invsqrt/normalized_horner.py; python invsqrt/heterogeneous_precision.py (NumPy).
