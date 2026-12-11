# Public frontier — 2026-12-11

We optimize the two standalone tasks independently. DFTHCSOS is deferred (a complete competition package may still be required). No geometric-mean targets guide these research tracks.

- [Invsqrt research](https://github.com/555tery/verifiable-quantum-circuit-compilation/issues/1)
- [DQI research](https://github.com/555tery/verifiable-quantum-circuit-compilation/issues/2)
- [Official competition and evaluation](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation)
- [Public code sharing rules](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/rules)

## External measurements (not independently reproduced by us)

| Task | Reference | Q | Reported official cost | Evidence / status |
|---|---|---:|---:|---|
| invsqrt | ozertuu lineage, 19ac00a3612d | 36 | 60127.786384860774 | [Dec 10 receipt](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/main/evals/2026-12-10-exp163-hybrid-chemistry.json), PASS, compiled reference |
| invsqrt | ThemBones v155 | 39 | 62993.50561189282 | [Nov 27 source rebuild](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/main/evals/2026-11-27-exp085-v20-portfolio.json), reported matching PASS evidence |
| DQI | JackVD dual moment | 899 | approx. 301529000000 | [Dec 10 research status](https://github.com/Acceleratorer/quantum-circuit-compilation-clean), reported verifier result, generator provenance pending |
| DQI | goodpjw2008 lineage, 0af13d330e75 | 900 | 305026837208.251 | [Dec 10 receipt](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/main/evals/2026-12-10-exp163-hybrid-chemistry.json), PASS, 102400 shots, zero observed errors |
| DQI | syed3000 source baseline | 890 | 336559961203.1761 | [Nov 27 source rebuild](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/main/evals/2026-11-27-exp085-v20-portfolio.json), reported PASS |

These are comparison points, not established absolute records or prize-eligible submissions by us. Audit source availability and licenses separately.

## Analytic gates

For invsqrt, let C = mean Toffoli + T/4. To beat 60127.786384860774, a candidate must satisfy C < 60127.786384860774/Q. For DQI, to beat the approximate 301.529B external reference, require T < 301529000000/(R Q^2). These inequalities are necessary, not sufficient: the official contract must also hold. Use certified lower bounds to eliminate architecture families; do not use empirical samples to claim universal lower bounds.

## Evidence policy

Keep source generation, mathematical contracts, resource profiles, verifier settings and receipts, and SHA-256 hashes. Distinguish reported results, our reproductions, conjectures, and proved statements. No restricted competition data, copied compiled artifacts, or credentials in Git. Confirm applicable public-sharing and prize conditions before submissions. No optimization of the verifier or exploitation of sampled inputs.

## Status

No official verifier has yet been run by this project. No original improvement is claimed.
