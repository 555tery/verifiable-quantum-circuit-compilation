# INV-006a — Reversible paired normalization

[← Central index](../../RESULTS_INDEX.md)

**Classification:** Reversible component

## Result

Paired normalization on all 2^22 basis inputs: Q=26, forward+inverse 270 CCX; Q=27–30: 260,252,244,238.

## Evidence and scope

[Generator](../../pair_normalizer.py), [CI](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48793815635); not a complete phase circuit.

## Validation

[Arithmetic and component CI](../validation/normalized-arithmetic.md). No complete new quantum circuit or competition score is established by these component tests.

## Original research note (2026-12-11)

[Source comment](https://github.com/555tery/verifiable-quantum-circuit-compilation/issues/1#issuecomment-7622271786). Historical note; local source links resolve to the task branch.

### Result 006 — reversible paired normalization and Chebyshev-corrected polynomial approximation

[Normalizer generator](../../pair_normalizer.py) and [CI PASS](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48793815635). Normalize x=4^e u, 1<=u<4, using four binary shift flags for shifts 16,8,4,2 and descending controlled swaps (only 22-s per shift when top s bits are zero). Multi-control synthesis reuses dirty wires and unused exponent flags; a restricted DP trades off clean and borrowed workspaces. Forward+inverse CCX counts at Q=26,27,28,29,30: 270,260,252,244,238. Exhaustive bit-parallel gate replay verified all 2^22 basis inputs including zero and uncomputation; native Kickmix verified 8255 sample inputs for the 26-qubit forward component and measured 135 Toffoli. CI also passed 27 Horner and 6 heterogeneous precision configurations.
