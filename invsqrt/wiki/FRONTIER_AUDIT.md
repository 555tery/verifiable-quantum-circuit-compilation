# Frontier architecture audit — 2026-12-12

## Decision
Pause local tuning of the post-INV-050 polynomial family. Full official incumbent INV-031 275031.59618394874; post-reset INV-050 317996.21912049723. INV-054 457893.68504716473, INV-055 425293.1497716434 (both full PASS); INV-056 and INV-057 full-domain single-shot PASS, full64 running at initial check.

## Evidence, not ranking claims
* ozertuu 36q 60127.786384860774 compiled public artifact (not independently rebuilt): https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/main/evals/2026-12-10-exp163-hybrid-chemistry.json
* ThemBones v155 39q 62993.51131455168, 1376.3745056320872 mean CCX, R33, published full PASS and third-party hash-matching source rebuild: https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/main/experiments/exp-085/receipts/source-build-v2.json
* Syed v17 43q 72440.3509518131, 1436.0940559924006 mean CCX, R34, independently source-rebuilt and verified by Acceleratorer: https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/main/evals/2026-11-23-exp062-invsqrt.json
* Syed v12 **actual architecture** and stage counts: https://github.com/nasir26/vqcc-kaggle/blob/main/notes/sources/syed_invsqrt_anatomy.md ; exact integer reconstruction: https://github.com/nasir26/vqcc-kaggle/blob/main/tasks/invsqrt/syed_model.py . Not assumed to be the identical algorithm of v155 or ozertuu. Source download blocked in chat; read-only CI attempts pinned archive retrieval and static inspection. No third-party code execution, no compiled circuit copied or submitted.
* marsyas attributed port uses signed input-bit rows, nested accumulator windows, Gidney measurement adders: https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/main/src/invsqrt/build.py . 92q, 148977.90224394592. Not the 39q architecture.

## Root coordinates (independent verification)
For n in [2^20,2^22), q=floor(sqrt(16n)), d=2q+1, h=n-ceil(d^2/64). Exact inverse n=h+ceil(d^2/64). Exhaustive JS enumeration of all 3145728 normalized integers confirms q in [4096,8191], h in [-512,511], no failures. 12+10 logical bits; not a physical Q claim. This is the coordinate chart used in published Syed v12 model. Its non-restoring division and numerator approximation are independently described in the cited model. Investigate an original reversible root/centered remainder encoder with tight workspace and direct non-restoring division; separate algebraic bounds, actual gate resources, and full official verifier results. Do not copy competitors' compiled artifacts or misattribute published techniques.

## Measured v12 budget (external profiling)
Normalization forward/inverse 51/43.25 mean CCX; root forward/inverse 96/96; divider 270/321; phase endpoint 113 with 33 arbitrary rotations; remainder is coefficient loading, numerator product, inverse and cleanup. Live width 46. Source: nasir26 anatomy above. This directly motivates studying reversible digit recurrence and the lifetime of input information rather than another polynomial approximation.

## Static archive retrieval succeeded

[Audit run 48862431105](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48862431105): pinned inner archive SHA-256 5d34399e677402091cd18505637c88711dcce9a64ad66e594f1dd1e8651ef405 matched, 320 files inspected. README explicitly documents Syed v12/v13 -> ThemBones -> Quantum 2026 v155 and identifies affine last DIV2 carry, phase dial rewrite and angle refit. The final package's dial recipe relocates a phase to an existing parity (one Toffoli and two T fewer in its documented rewrite). No upstream code executed or copied into our repository. Detailed inventory archived by CI. This confirms lineage of the 39q release, not the exact ozertuu architecture.
