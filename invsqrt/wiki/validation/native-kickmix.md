# Native Kickmix CI validation

[← Central index](../../RESULTS_INDEX.md)

[Historical source](https://github.com/555tery/verifiable-quantum-circuit-compilation/issues/1#issuecomment-7621727892)

### Native Kickmix CI validation — 2026-12-11

[Workflow run 48790552014](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48790552014). Kickmix 1.0.0 on GitHub Ubuntu runners. Fixed decimal angle export in a669ea3; both original algorithms unchanged. Each generator independently reproduced its full-domain local check (3,133,452 inputs, zero errors). Native simulator smoke check: 8,255 inputs for each candidate, zero phase failures, zero dirty scratch, zero corrupted inputs. Prefix: Q=30, Toffoli=80,658, T-like=1, general rotations=31,173, worst ratio=.2735839101. Walsh: Q=30, Toffoli=1,206, T-like=0, general rotations=15,326, worst sampled ratio=.8461647332. Native resource lower costs excluding general rotations: 2,419,747.5 and 36,180. Official competition verifier was skipped on both jobs because no Kaggle credentials configured. No competition PASS or full score claimed.
