# Invsqrt — research results index

Canonical record for benchmark I; new research, proofs, experiments and validation receipts belong on the task-1-invsqrt branch, not in issue comments. Issue #1 remains a discussion and coordination thread. [Historical issue comments](RESEARCH_LOG.md) are preserved verbatim.

## Results

| ID | Type | Statement / result | Evidence and limitations |
|---|---|---|---|
| INV-001 | Certified restricted lower bound | Exact affine minimax partition: 7,295 arbitrary intervals; 9,908 clipped prefix leaves; 9,910 full leaves. Mixed bit-affine obstruction gives 9,906 and 9,910 respectively. | [Proof](AFFINE_FRONTIER.md), [certificate](affine_frontier.py); not a gate-count lower bound. |
| INV-002 | Certified restricted frontier | Degree 2–6 full-prefix leaf count bounds: 731–1,212; 182–353; 76–175; 46–101; 31–71. | [Certificate](degree_frontier.py); not a global circuit bound. |
| INV-003 | Complete circuit | Prefix-Möbius, Q=30, 80,658 CCX, 31,173 general rotations, 1 T-like; all valid inputs pass local deterministic check. | [Experiment](PREFIX_CIRCUIT_EXPERIMENT.md), [generator](prefix_circuit.py); native smoke and single-shot full-domain verifier receipts below. |
| INV-004 | Complete circuit | Walsh, Q=30, 1,206 CCX, 15,326 general rotations, 0 T-like; all valid inputs pass local deterministic check. Parseval lower bound 7,333 coefficients for 57 full blocks of this partition. | [Proof and experiment](WALSH_FRONTIER.md), [generator](walsh_frontier.py); not a global gate bound. |
| INV-005 | Certified classical datapath | Normalized polynomial with exact integer coefficients and heterogeneous residual precision. Cubic 64 rows; per-term precision 15,14,8 instead of 15,15,15 for B=30. | [Proof](NORMALIZED_PHASE.md), [Horner](normalized_horner.py), [precision optimizer](heterogeneous_precision.py); not a complete reversible implementation. |
| INV-006a | Reversible component | Paired normalization on all 2^22 basis inputs: Q=26, forward+inverse 270 CCX; Q=27–30: 260,252,244,238. | [Generator](pair_normalizer.py), [CI](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48793815635); not a complete phase circuit. |
| INV-006b | Certified classical datapath | Chebyshev correction halves the table size at B=29 for d=2,3,4,6: 256→128, 64→32, 32→16, 16→8. | [Generator](cheb_phase.py), [CI](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48794097159); gate-cost improvement not established. |

## Validation and benchmark receipts

| Candidate | Validation status | Reference |
|---|---|---|
| Prefix-Möbius / Walsh | Native Kickmix 1.0.0, 8,255 inputs each; zero failures, restored input and scratch | [run 48790552014](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48790552014) |
| Prefix-Möbius / Walsh | Original hash-pinned verifier, full domain once per input; job step succeeded. Full 64-shot protocol status must be checked separately. | [run 48792143939](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48792143939), single-shot artifacts |
| Normalized arithmetic | 27 Horner, 6 heterogeneous, 15 Chebyshev configurations and 5 reversible normalizer configurations; CI PASS | [run 48794097159](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48794097159) |

Public comparison: [PUBLIC_FRONTIER.md](../PUBLIC_FRONTIER.md). Do not label public reports as official leaderboard ranks without evidence. Use original verifier JSON for measured scores and distinguish single-shot, full 64-shot and actual leaderboard submission. No new scores are certified by this index alone.

## Open research priorities

1. Narrow reversible arithmetic: lookup, multiply/accumulate, alignment and cleanup.
2. Minimize actual qubit count × Toffoli-equivalent cost, not isolated gate counts or classical proxies.
3. Build and verify full new KMX candidates.
4. Novelty audit and comparison with public architectures.

## Recording protocol

For each new result, add a stable INV-NNN identifier, exact statement, scope, proof or source path, reproduction command, validation status and (if applicable) immutable CI run/receipt. Separate proven statements, computationally verified results, estimates, conjectures and failed approaches. Update this index alongside implementation. Retain source history and do not duplicate routine progress into issue comments.
