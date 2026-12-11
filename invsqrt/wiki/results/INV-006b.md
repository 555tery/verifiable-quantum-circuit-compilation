# INV-006b — Chebyshev correction

[← Central index](../../RESULTS_INDEX.md)

**Classification:** Certified classical datapath

## Result

Chebyshev correction halves the table size at B=29 for d=2,3,4,6: 256→128, 64→32, 32→16, 16→8.

## Evidence and scope

[Generator](../../cheb_phase.py), [CI](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48794097159); gate-cost improvement not established.

## Validation

[Arithmetic and component CI](../validation/normalized-arithmetic.md). No complete new quantum circuit or competition score is established by these component tests.

## Original research note (2026-12-11)

[Source comment](https://github.com/555tery/verifiable-quantum-circuit-compilation/issues/1#issuecomment-7622271786). Historical note; local source links resolve to the task branch.

[Chebyshev correction](../../cheb_phase.py): for r=d+1 replace the first omitted monomial s^r by s^r-2^(1-r)T_r(s), a degree <=d polynomial. For rho=1/(2^(k+1)+1) and b_j=binom(2j,j)/4^j, the relative error is <=(1+rho)[b_r rho^r/2^(r-1)+b_(r+1)rho^(r+1)/(1-rho)]+(2d+1)/2^B, with nearest coefficient and Horner rounding and normalized function >=1/2. All 15 tested configurations passed local exhaustive checks. At B=29, coefficient-table rows for degrees 2,3,4,6 fall from 256,64,32,16 to 128,32,16,8 respectively; observed worst tolerance ratios .655746,.626859,.400277,.236581. CI follow-up [run 48794097159](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48794097159). Larger blocks increase higher-order coefficient widths, so this is not a gate-count reduction by itself. Normalizer is a quantum component only, not a complete invsqrt circuit; polynomial model still classical. No official new score or novelty claim.
