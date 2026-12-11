# Walsh phase frontier — 2026-12-11

## Exact synthesis identity

On a dyadic block with indicator P, write the real phase as a Walsh expansion in the free bits. For mask k let p_k be the XOR of its selected input bits and chi_k=(-1)^p_k. For bits P,p,

    P*(-1)^p = (P XOR p) - p.

Thus a term c P chi_k is synthesized by toggling the prefix flag with CX gates, applying the phase c, undoing the CX gates, and applying a compensating phase -c to parity p_k. The latter is summed globally over blocks for each mask. No CCX is used for individual parity monomials. The zero mask is handled by the phase on P alone. Phases are interpreted modulo one turn.

## Certified approximation

For a block of length L=2^m starting at a>0, take F(x)=floor(S/sqrt(x)), S=2^48. The FWHT yields exact integer coefficients w_k, so F(x)/S=sum_k w_k chi_k(x)/(SL). Dropping terms of smallest absolute value with tail sum A gives absolute error at most A/(SL). Each retained coefficient is rounded to a multiple of 2^-64, adding at most L/2^65 error, and the sample floor adds at most 1/S. Reserve these errors before pruning, using the conservative tolerance F(b)/(SD), b=a+L-1 and D=2^24. This works even if the last block extends beyond the valid domain. The largest signed sum and L1 tail fit int64: true Walsh coefficients for x^-1/2 on a dyadic interval are nonnegative by its Laplace integral; flooring introduces at most L error per coefficient, so total absolute transform magnitude is <= L*S/sqrt(a)+L^2 < 2^63.

Dynamic programming minimizes retained support plus a fixed penalty per block for this pruning rule. A separate tree DP minimizes prefix CCX cost in the restricted forest architecture: compute one full prefix per group and traverse at most seven further bits, with clean prefix flags. It is not a global circuit optimization theorem.

## Parseval exclusion

For a complete block assume a *real*, unwrapped approximation g with |g(x)-f(x)|<=f(x)/D and Walsh support of size r. With delta=ceil((F(a)+1)/D)+1 (the code uses the equivalent safe integer bound floor((F(a)+D)/D)+1), |Sg(x)-F(x)|<=delta. Parseval for the unnormalized transform implies sum_{omitted k} w_k^2 <= L^2 delta^2, regardless of the retained coefficients chosen. Summing the smallest squared coefficients gives a rigorous necessary support bound. On the 57 complete blocks of the penalty-4 partition, the sum is >=7333, while our construction retains 13052 coefficients there. This is not a global lower bound over other partitions, phase lifts, or arithmetic circuits; it is not a T-count bound.

## Measured local experiment

Reproduce: python invsqrt/walsh_frontier.py --penalties 4,16,64,256 --out walsh.kmx (NumPy).

| penalty | blocks | Q | CCX | CX | X | Z_POW | all operations | max error/tolerance |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|4|58|30|1206|87016|326|15326|103874|0.8884629964807236|
|16|50|30|1174|91998|310|15680|109162|0.8861909003551456|
|64|38|30|1126|107128|286|16908|125448|0.863441315756397|
|256|28|30|1086|139674|266|20064|161090|0.8216843815870529|

Every variant: 3133452 valid inputs, zero failed local phase checks; symbolic replay checks phase predicates and complete uncomputation over all 22-bit basis assignments. Fixed-point modular reconstruction uses uint64, followed by float64 error evaluation. Penalty 4 KMX SHA256 8c44603307f87e9caf0e721cfff75f14b86b17e208ae808722633f1a3a798cb6. All 15326 nonzero rotations are non-Clifford by their exact emitted angles. The CCX-only cost is 36180, vs 2419740 previously. To beat 60127.786 at Q=30, official T must be <=3193, less than one T per existing rotation. If each rotation independently required at least one T, the cost would be >=151125; this is a conditional estimate, NOT an official scoring statement. Need shared arithmetic/phase synthesis rather than independently synthesizing angles.

Official Kickmix parser, scoring and verifier NOT run. Novelty relative to Walsh/phase-polynomial literature not established. No competition record claimed.
