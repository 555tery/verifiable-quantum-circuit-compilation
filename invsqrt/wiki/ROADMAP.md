# Open research priorities — architecture reset (INV-035)

[← Central index](../RESULTS_INDEX.md) · [Resource barrier and new algebraic models](results/INV-035.md) · [Benchmark comparison](BENCHMARKS.md)

The INV-030–034 lookup tensor work is retained but deprioritized. Current own confirmed 275031.59618394874; identified external 60127.786384860774 at Q=36. Compare against both own best and external benchmark. Never claim a global record from public receipts alone.

1. **Phase-coordinate / in-place synthesis.** Target a reversible encoding of the output phase instead of separate coefficient, square, and phase-product words. Investigate prefix interval recoding and low-workspace coherent threshold computation.
2. **Fused short accumulators.** Compute signed weighted arithmetic blocks, emit binary phases, and erase/reuse scratch. Optimize product/accumulate together with output phase synthesis; no isolated QROM optimization unless it improves a full architecture.
3. **External source architecture audit.** Inspect the public licensed v155 generator, reproduce independently if possible, profile stage resource counts, and document ideas with attribution. Current evidence is a published hash-matched rebuild receipt, not our own source audit.
4. **Resource screening before implementation.** Aim Q=35–40, R=32–64, then calculate CCX allowance using a certified slack and the official formula. Intermediate milestone Q<=44, R<=100; do not treat these targets as achieved. Explore multiple architecture families and reject poor bounds early.
5. Keep mathematical full-domain error certificates and exact all-branch restoration. For every runnable selected candidate run the unchanged official single-shot and full 64-shot verifier and record immutable receipts. No optimizer or verifier exploits.

## Structural milestone INV-036

[Compact cyclic phase extraction](results/INV-036.md) separates the encoder from the phase layer: 33 qubits, at most 246 CCX, 32 general rotations and one T for the phase layer alone, with a normalized code spending at most half the tolerance. Prioritize a constructive encoder/decoder fitting the remaining modeled budget (~1357 CCX total at Q=33). Do not require nearest rounding if another admissible monotone code is simpler. Prefer structural lemmas and resource bounds to further small local optimizations; implement full candidates once the architecture has a defensible resource path.

## Structural milestone INV-037

[Affine prefix codes](results/INV-037.md): a reversible 25+p-bit mantissa code with positive (including even) affine multipliers, exact slope feasibility, and optimal dyadic partition counts for fixed p and nearest-prefix membership. At target phase-stage Q=40 (p=7), 7,167 leaves are necessary in that restricted class. Explicit per-leaf lookup is therefore not a viable architecture. Focus on the table-free tangent identity (cubic slope from output prefix and dyadic intercept), cheap coherent prefix/threshold extraction, and alternative recodings. The exact certificate is analytical/classical only, not an official circuit result.

## Structural milestone INV-038

[Newton residual recoding](results/INV-038.md) combines 66–94 certified input intervals with one Newton step affine on each fixed seed fiber. Full normalized-domain experiments verify the monotone 26-bit overlap code, with 34-qubit, 268-CCX, 43-rotation sufficient phase-layer bound. Preserve the structural-first policy but accompany analytic models with exact full-domain computations whenever feasible. Next: synthesize the short Newton residual from the seed and fiber offset without full-width products; compare several representations before full-circuit work.

## Structural milestone INV-039

[Modular Newton anchor](results/INV-039.md): recover V from seed and 10–11 low input bits using a coarse inverse-square anchor; independently compute the fine correction from a modular residue and low-window Taylor/Horner polynomial. Full normalized-grid experiments certify 25-bit logical seed/residue codes, including reduced precision. Next prove an efficient coherent lifting/erasure and short-product circuit; logical width alone is not a physical resource bound.

## INV-040 implementation checkpoint

[Full reversible Newton reference](results/INV-040.md) is the first measured-circuit attempt after the architecture reset. Run unchanged official verifier while developing structural improvements. Separate actual full-circuit scores from component bounds, and use stage counts to select the next bottleneck. Retain the incumbent until a better full PASS.

## INV-041 parallel experiment

[Two-window Newton arithmetic](results/INV-041.md) certifies 16-bit residual and 16-bit second product accumulator on the full normalized grid; actual circuit resource selection and official verification run independently of INV-040. Continue reducing the seed stage and converting logical recoding width into physical Q.

## INV-042: direct Horner alternative

[Correlated nested windows](results/INV-042.md) avoid seed and Newton residual stages measured as expensive in INV-040. Fit intercepts jointly against both actual truncations, compare fused and split accumulator circuits, certify and run original full verifier while pursuing compact lifting. Retain all comparisons and do not promote a proxy as score.

## INV-043: eliminate row-product registers

[Direct controlled-add windows](results/INV-043.md) use reversible MAJ/inverse with conditional sum only, exactly 3n-2 CCX and one clean carry for equal-length addition. Test both operand orientations and full Horner architecture while official INV-042 runs; the new physical Q and score must be measured, not inferred from macro width alone.

## INV-044: hybrid carries and measurement erasure

[Hybrid clean/borrowed carries](results/INV-044.md) prove a 3n-2-s CCX bound with s clean carry stages, reuse unused row-padding bits, and test the complete Horner circuit while INV-043 verifies. Keep prioritizing total width and measured score, not isolated gate savings.

## INV-045: split variable slope

[Split-slope fine-grid model](results/INV-045.md) reduces the simultaneously live variable slope and eliminates integer rounding coupling between phase terms. Compare the three phase decompositions and two arithmetic primitives using official scores. INV-043 shrank Q by ten but did not improve total cost; pursue architecture-level elimination of live words.

## INV-046: deferred shared lookup correction

[Deferred joint erasure](results/INV-046.md) replaces repeated coefficient restoration by a single shared ANF/prefix correction after arithmetic. Test rank-factorized forward loading and hybrid arithmetic with full-domain outcome-phase certification. This targets repeated lookup work, not the unresolved full in-place encoder.

## INV-047: independent weighted phase blocks

[Disjoint weight blocks](results/INV-047.md) combine split-slope arithmetic with deferred joint lookup cleanup and exact phase factorization; screen width and rotation tradeoffs using actual gates. Compare an unsplit control as well as smaller blocks, and keep the incumbent unless a new full PASS improves score.

## INV-048: stream coefficient digits

[Streamed digits and cyclic phase](results/INV-048.md) replace a full C register by short chunks and generalize INV-036 to the current fine-grid phase words; test actual resources with deferred measurement correction. The new primitives may trade lookups for lower Q; compare against whole-word and padded controls.

## INV-049: exact partial evaluation

[Extended-address partial evaluation](results/INV-049.md) trades high residual bits for pre-evaluated intercepts and optional slope constants, reducing multiplication widths without changing the certified phase. Compare against g=0 cyclic-phase control; do not claim a gain if expanded QROM outweighs arithmetic savings.

## INV-050: signed digit high product

[Signed radix-four product](results/INV-050.md) reduces binary addition rows of the unfiltered high slope product via table-addressed digit flags, controlled shifts and sign complement. Positive-cut windows are deliberately left unchanged. Compare matched binary resource proxies and official full score, including extra controls/lookup cost.

## INV-051: signed truncated inner product

[Signed inner windows](results/INV-051.md) derive the exact local carry defect and absorb the signed truncation error via a newly certified intercept fit. Stream table-addressed signed digit groups; compare official score against incumbent and external reference. Exact correction identity is proved and tested but not emitted in this approximate candidate.

## INV-052: local variable Booth digits

[Local modified Booth window](results/INV-052.md) gives a one-sided defect <=h and eliminates the need for a separate variable signed-digit register. Full-domain exact refit accepted four configurations. Evaluate combined signed high slope, original inner product and dynamic outer digits; report full score, including shift overhead.

## INV-053: biased signed blocks

[Biased Booth blocks](results/INV-053.md) eliminate sign-specific phase extraction and full outer accumulator by folding fixed block biases into the intercept. Compare reachable-bound short words against unsplit control and full official score.

## INV-054: remove variable Horner slope

[Separate linear and square phases](results/INV-054.md) replaces nested slope computation by symmetric square of the residual and independent signed linear product. Eight exact full-domain fits passed locally; full circuit is screened and verified independently. No claim that logical width translates directly to physical Q.

## INV-055: midpoint-folded triangular square

[Folded square](results/INV-055.md) applies INV-021 folding to independent fine-grid square phases, cutting square and quadratic product widths without extra non-Clifford gates for folding. Full-grid refit and official circuit comparison remain separate.

## INV-056: lattice-constrained slope precision

[Common zero digits](results/INV-056.md) force the low one or two radix-four digits to vanish on every address by exact joint intercept/slope refitting. Compare p3 and p4, including unrestricted controls. Smaller coefficient width is certified numerically; official full score remains decisive.

## INV-057: joint lattice refit

[Joint slope/curvature lattice](results/INV-057.md) removes common low digits of both coefficient words, jointly refits folded slope and intercept, and reuses the full folded-square circuit. Seven exact full-domain fits, one negative configuration. Compare official cost with INV-056 and incumbent, including narrower coefficient loads and changed phase slack.

## Frontier architecture reset (2026-12-12)

[Public frontier audit](FRONTIER_AUDIT.md): stop local polynomial tuning pending INV-056/057 receipts. Prioritize root coordinates, digit-recurrence division, and compact information-preserving register reuse as documented in Syed v12; distinguish this from uninspected v155 and ozertuu. Static archive audit only, no execution of upstream source.

## INV-058: root-coordinate baseline

[In-place root and reciprocal division](results/INV-058.md) replaces the polynomial architecture by a standard nonrestoring digit recurrence with compact reversible coordinates. Four remainder bits cleared by Clifford; independently checked gate macros and full-domain numerical approximation. First end-to-end baseline retains numerator work and quotient bits; next target live-range overlap and direct divider row reuse, not local polynomial tuning.

## INV-059: remove duplicate numerator and stream zero-feed quotient

[Zero-feed history](results/INV-059.md) gives exact recovery of prior signs from current residue and odd divisor, allowing coherent cleanup after each phase group. Keep correction target as feed directly instead of compute-copy-uncompute. Compare actual official score against corrected INV-058 and incumbent.

## INV-060: narrow numerator coefficient

[Interval numerator refit](results/INV-060.md) uses exact quotient constraints to fit per-address rounding bias and narrow coefficients. Signed direct accumulation avoids full row buffers; test full official score with corrected lifetimes. Avoid extrapolating local arithmetic width into overall score.

## INV-061: short residual product and live ranges

[Split signed residual](results/INV-061.md) uses three constant low bits of delta, a nine-bit signed low accumulator, and a ten-bit high residual. Remove centering flags before interpolation and compare unloading slope before multiplication. Full-domain exact phase unchanged; test against INV-060 and incumbent.

## INV-062: optimize the actual public frontier

[Attributed frontier reproduction](results/INV-062.md) replaces isolated architecture tuning with a pinned source rebuild of v155 and research-only pinned artifact acquisition of ozertuu. Apply prior reachable-state/measurement-erasure/parity equivalence directly to those circuits. Separate own results, external baseline reproduction, and derived results; preserve licensing and source provenance. No contest submission without eligibility check.

## INV-063: affine frontier gate synthesis

[Affine frontier rewrite](results/INV-063.md) generalizes reachable CCX/CCZ replacements to two-wire affine forms and recovers knowledge after paired measurement-conditioned operations. Use pinned v155 source build from INV-062; compare official scores separately from baseline and own incumbent.

## INV-064: physical packing on actual frontier

[Lifetime packing](results/INV-064.md) reuses globally zero wires, optionally compresses equal deterministic functions and restores physical input mapping. Test two variants of actual v155 instead of further local arithmetic tuning.

## INV-065: branch-local proof instead of global predicate multiplication

[Structured scope analysis](results/INV-065.md) evaluates each hypothetical taken branch locally then joins by exact mux at POP. Test whether this exposes dependencies lost by INV-063's globally bounded symbolic tracking.

## INV-066: exact full-domain angle refit and snapping

[Phase feature refit](results/INV-066.md) extracts all 33 rotation activations in one dyadic phase word, then uses exact integer feasibility and bounded LP to improve slack or remove arbitrary rotations. Independent official protocol on both lanes.

## INV-067: local nonlinear pair collapse and source map

[Affine pair collapse](results/INV-067.md) synthesizes affine windows exactly; map concrete upstream divider/carry functions for structural modifications. Do not equate repeated official PASS of identical artifacts with progress.

## INV-068: concrete carry gadget fusion

[Carry fusion](results/INV-068.md) targets the compute/copy/HMR pattern identified in the upstream parity carry function. Test exact local identities and resulting physical packing, without bypassing upstream source hash checks.

## INV-069: predicate-restricted algebraic proofs

[Predicate phase](results/INV-069.md) searches conditional affine CCX and quadratic CCZ representations, with exact full symbolic validation of projected proposals. Only 13 CCZ in v155; not expected to close the external gap by phase corrections alone.

## INV-070: exact affine idle-interval lending

[Idle lending](results/INV-070.md) targets peak cuts and proves independent endpoint relations rather than only equal functions. Both source-rebuilt baseline and fused variant, with physical packing and full verifier.

## INV-071: Fredkin and peak-rank diagnostic

[Experiment](results/INV-071.md): exact affine swap/toggle decomposition on all-basis and full promised domain; rank lower bound from valid sampled branch states at pressure peaks.
