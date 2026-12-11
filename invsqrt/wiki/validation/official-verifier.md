# Original verifier CI

[← Central index](../../RESULTS_INDEX.md)

[Historical source](https://github.com/555tery/verifiable-quantum-circuit-compilation/issues/1#issuecomment-7621970491)

### Official verifier CI (QArena bundle) — 2026-12-11

The supplied QArena ZIP and the pinned public `qarena-ai/invsqrt` revision `6ac78ec5ace6dfd5831ccac2547041408f5d8278` have identical verifier Git blob SHA `1fa529e9790a5cb000ee7f084e197c9252e5f9d7`; SHA-256 `ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a` also matches the published manifest. CI checks the verifier and license hashes, retains license/NOTICE, uses no Kaggle credentials or submissions. Both unchanged deterministic circuits are evaluated first with all 3,133,452 inputs once (batch size 292, which divides the domain), then with default 64 shots per input (200,540,928 shots, default batch 256), independent salts and separate JSON artifacts. First attempt failed before verification because the single-shot domain was not divisible by the default batch size; corrected in a1ccae19. [Current run](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48792143939). Kickmix 1.0.0 PyPI build, not the byte-identical competition binary. No full score claimed until actual verdict.

## Later status recorded in the previous index

Both single-shot full-domain workflow steps succeeded. Full 64-shot completion and exact score receipts are not asserted here. Check the [run](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48792143939) and original JSON artifacts.
