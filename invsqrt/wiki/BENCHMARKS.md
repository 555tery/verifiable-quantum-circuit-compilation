# Benchmark comparison

[← Central index](../RESULTS_INDEX.md)

[Public frontier and source references](../../PUBLIC_FRONTIER.md).

[Original verifier CI](validation/official-verifier.md) · [Native Kickmix CI](validation/native-kickmix.md).

Use original verifier JSON for measured scores and distinguish single-shot, full 64-shot and actual leaderboard submission. Do not treat publicly reported scores as verified leaderboard ranks. Historical counts and proxy costs on result pages are not measured full scores.

## Full official receipts (2026-12-11)

| Candidate | Score | Q | Mean CCX | General rotations | Shots | Run |
|---|---:|---:|---:|---:|---:|---|
| INV-004 Walsh | 3843407.7276601694 | 30 | 1206 | 15326 | 200540928 | [48792143939](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48792143939) |
| INV-010 low-qubit Walsh | 2909038.5343747167 | 24 | 2688 | 13721 | 200540928 | [48799754292](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48799754292) |

INV-010 tested commit 13926e2a5bf75aa51339269346699110cf69d571; job 150034308787; official PASS, worst error/tolerance 0.9792101318492265 at x=14336; canonical KMB SHA-256 e6afc80f2d43654130cc68d2a686a861bd13165f0b6d4bf8926ffad403547c9b. Rotation epsilon 1.8857860187793563e-16. No leaderboard submission asserted. Other ongoing runs are not assigned full-protocol scores here.
