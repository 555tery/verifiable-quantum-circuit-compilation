# Historical research log — issue #1

Imported verbatim from issue #1 on 2026-12-11. Statements are historical, including superseded validation status. The canonical current index is [RESULTS_INDEX.md](RESULTS_INDEX.md). Links to main are retained as in the original comments.

[Original comment](https://github.com/555tery/verifiable-quantum-circuit-compilation/issues/1#issuecomment-7620818915)

### Independent result 001 — exact affine and bit-affine architecture exclusion

[Proof and scope](https://github.com/555tery/verifiable-quantum-circuit-compilation/blob/main/invsqrt/AFFINE_FRONTIER.md) · [Integer certificate](https://github.com/555tery/verifiable-quantum-circuit-compilation/blob/main/invsqrt/affine_frontier.py).

For ideal relative tolerance 2^-24, the scaled chord is the exact discrete affine minimax approximation on any consecutive interval. Feasibility is decided by at most two radical sign comparisons, using only integer arithmetic. Greedy maximal feasible intervals are globally optimal for this partition class. Exact counts: 7,295 arbitrary intervals; 9,908 clipped binary-prefix affine leaves; 9,910 fully contained prefix affine leaves. A mixed rectangle obstruction for general bit-affine phases proves lower bounds 9,906 and 9,910 respectively (the latter matches the affine upper bound). Both obstructions account for phase modulo one.

This is a restricted architecture bound, not a gate-count lower bound, a new circuit, or a Kaggle verifier PASS. The mathematical tolerance is modeled, not implementation-specific phase rounding. Novelty audit pending. Next: higher-order mixed differences and joint resource bounds for direct phase synthesis.

---

[Original comment](https://github.com/555tery/verifiable-quantum-circuit-compilation/issues/1#issuecomment-7620928500)

### Result 002 — transfer from our research index: higher-degree prefix-phase frontier

Methods inspired by C-258 (finite differences), COL-016a/COL-035a (dyadic cylinders), C-285–288 (certified exclusions), not direct applications of those theorems. See [our research index](https://github.com/555tery/quandle-orbit-series/blob/main/RESULTS_INDEX.md) and [Collatz index](https://github.com/555tery/quandle-orbit-series/blob/main/COLLATZ_RESULTS_INDEX.md).

[Proof and executable integer certificate](https://github.com/555tery/verifiable-quantum-circuit-compilation/blob/main/invsqrt/degree_frontier.py).

For full dyadic prefix leaves contained in the valid domain and real multilinear bit-phase polynomials of degree <=d, exact computed lower and constructive upper leaf counts are: d=1 (9910,13452; earlier exact optimum 9910), d=2 (731,1212), d=3 (182,353), d=4 (76,175), d=5 (46,101), d=6 (31,71). The lower test uses the (d+1)-fold mixed difference across disjoint bit masks with rigorously enclosed radicals; the upper construction uses a binomial Taylor remainder bound or exact interpolation. The mathematical phase is modulo one; no official gate synthesis/rounding/verifier has been run. Counts do not bound gate cost by themselves. Next: optimize shared monomial evaluation, joint phase/width resource cost, and compare with public generators.

---

[Original comment](https://github.com/555tery/verifiable-quantum-circuit-compilation/issues/1#issuecomment-7621321049)

### Result 003 — first generated circuit and exhaustive local test

[Generator](https://github.com/555tery/verifiable-quantum-circuit-compilation/blob/main/invsqrt/prefix_circuit.py) · [Experiment](https://github.com/555tery/verifiable-quantum-circuit-compilation/blob/main/invsqrt/PREFIX_CIRCUIT_EXPERIMENT.md).

Degree-4 truncated Boolean Möbius expansion with shared monomial trie: Q=30, 80,658 CCX, 31,176 rotations, 114,928 operations. All 3,133,452 valid inputs passed the local phase check (worst tolerance ratio 0.273584); symbolic replay proves correct rotation predicates and clean restored wires across the full 22-bit space. No measurement. Independent monomial version used 331,614 CCX. Official parser/verifier and exact scoring not run. CCX-only cost 2,419,740 exceeds public frontier; this is a correctness baseline, not a leaderboard improvement. Next: eliminate per-monomial rotations using shared fixed-point phase arithmetic.

---

[Original comment](https://github.com/555tery/verifiable-quantum-circuit-compilation/issues/1#issuecomment-7621609174)

### Result 004 — Walsh phase synthesis and shared prefix forest

[Generator](https://github.com/555tery/verifiable-quantum-circuit-compilation/blob/main/invsqrt/walsh_frontier.py) · [Proof and experiment](https://github.com/555tery/verifiable-quantum-circuit-compilation/blob/main/invsqrt/WALSH_FRONTIER.md).

Identity P*(-1)^p=(P XOR p)-p eliminates per-monomial CCX; aggregate compensating parity phases across blocks. Exact integer L1 pruning certifies approximation, and dynamic programming shares prefix predicates. Q=30, CCX=1206 (was 80658), Z_POW=15326 (was 31176); all 3133452 valid inputs pass local check, worst tolerance ratio 0.888463, symbolic clean uncomputation. CCX-only cost 36180. Parseval gives >=7333 Walsh coefficients for real approximation on the 57 full blocks of this partition, not a global circuit or T bound. To beat the public 60127.786 reference, official T must be <=3193; all 15326 rotations are individually non-Clifford. Official verifier/scoring not run. Next: shared fixed-point arithmetic and compressed phase synthesis rather than separate rotation per Walsh coefficient.

---

[Original comment](https://github.com/555tery/verifiable-quantum-circuit-compilation/issues/1#issuecomment-7621727892)

### Native Kickmix CI validation — 2026-12-11

[Workflow run 48790552014](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48790552014). Kickmix 1.0.0 on GitHub Ubuntu runners. Fixed decimal angle export in a669ea3; both original algorithms unchanged. Each generator independently reproduced its full-domain local check (3,133,452 inputs, zero errors). Native simulator smoke check: 8,255 inputs for each candidate, zero phase failures, zero dirty scratch, zero corrupted inputs. Prefix: Q=30, Toffoli=80,658, T-like=1, general rotations=31,173, worst ratio=.2735839101. Walsh: Q=30, Toffoli=1,206, T-like=0, general rotations=15,326, worst sampled ratio=.8461647332. Native resource lower costs excluding general rotations: 2,419,747.5 and 36,180. Official competition verifier was skipped on both jobs because no Kaggle credentials configured. No competition PASS or full score claimed.

---

[Original comment](https://github.com/555tery/verifiable-quantum-circuit-compilation/issues/1#issuecomment-7621970491)

### Official verifier CI (QArena bundle) — 2026-12-11

The supplied QArena ZIP and the pinned public `qarena-ai/invsqrt` revision `6ac78ec5ace6dfd5831ccac2547041408f5d8278` have identical verifier Git blob SHA `1fa529e9790a5cb000ee7f084e197c9252e5f9d7`; SHA-256 `ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a` also matches the published manifest. CI checks the verifier and license hashes, retains license/NOTICE, uses no Kaggle credentials or submissions. Both unchanged deterministic circuits are evaluated first with all 3,133,452 inputs once (batch size 292, which divides the domain), then with default 64 shots per input (200,540,928 shots, default batch 256), independent salts and separate JSON artifacts. First attempt failed before verification because the single-shot domain was not divisible by the default batch size; corrected in a1ccae19. [Current run](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48792143939). Kickmix 1.0.0 PyPI build, not the byte-identical competition binary. No full score claimed until actual verdict.

---

[Original comment](https://github.com/555tery/verifiable-quantum-circuit-compilation/issues/1#issuecomment-7622112565)

### Result 005 — normalized polynomial phase with certified heterogeneous residual precision

[Proof and experiment](https://github.com/555tery/verifiable-quantum-circuit-compilation/blob/main/invsqrt/NORMALIZED_PHASE.md), [fixed-point model](https://github.com/555tery/verifiable-quantum-circuit-compilation/blob/main/invsqrt/normalized_horner.py), [precision optimizer](https://github.com/555tery/verifiable-quantum-circuit-compilation/blob/main/invsqrt/heterogeneous_precision.py). Normalize x=2^j u, u in [1,2), fold parity j mod 2 into coefficients and separate exact power-of-two scale. Exact integer coefficient generation and rational error bounds. Cubic k=5,B=29: only 64 coefficient rows, certified relative tolerance ratio <=.702527, observed .444302, zero failures on all 3,133,452 inputs. For cubic B=30, heterogeneous residual bits (15,14,8) instead of (15,15,15), schoolbook proxy 1440 -> 995, certified ratio .886071. All tested variants passed. A binary output-phase word would use at most B+10 rotations, but full reversible arithmetic, alignment, width and cleanup are NOT implemented; no KMX score or quantum gate improvement claimed. Need narrow streaming layout.

---

[Original comment](https://github.com/555tery/verifiable-quantum-circuit-compilation/issues/1#issuecomment-7622271786)

### Result 006 — reversible paired normalization and Chebyshev-corrected polynomial approximation

[Normalizer generator](https://github.com/555tery/verifiable-quantum-circuit-compilation/blob/main/invsqrt/pair_normalizer.py) and [CI PASS](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48793815635). Normalize x=4^e u, 1<=u<4, using four binary shift flags for shifts 16,8,4,2 and descending controlled swaps (only 22-s per shift when top s bits are zero). Multi-control synthesis reuses dirty wires and unused exponent flags; a restricted DP trades off clean and borrowed workspaces. Forward+inverse CCX counts at Q=26,27,28,29,30: 270,260,252,244,238. Exhaustive bit-parallel gate replay verified all 2^22 basis inputs including zero and uncomputation; native Kickmix verified 8255 sample inputs for the 26-qubit forward component and measured 135 Toffoli. CI also passed 27 Horner and 6 heterogeneous precision configurations.

[Chebyshev correction](https://github.com/555tery/verifiable-quantum-circuit-compilation/blob/main/invsqrt/cheb_phase.py): for r=d+1 replace the first omitted monomial s^r by s^r-2^(1-r)T_r(s), a degree <=d polynomial. For rho=1/(2^(k+1)+1) and b_j=binom(2j,j)/4^j, the relative error is <=(1+rho)[b_r rho^r/2^(r-1)+b_(r+1)rho^(r+1)/(1-rho)]+(2d+1)/2^B, with nearest coefficient and Horner rounding and normalized function >=1/2. All 15 tested configurations passed local exhaustive checks. At B=29, coefficient-table rows for degrees 2,3,4,6 fall from 256,64,32,16 to 128,32,16,8 respectively; observed worst tolerance ratios .655746,.626859,.400277,.236581. CI follow-up [run 48794097159](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48794097159). Larger blocks increase higher-order coefficient widths, so this is not a gate-count reduction by itself. Normalizer is a quantum component only, not a complete invsqrt circuit; polynomial model still classical. No official new score or novelty claim.

---
