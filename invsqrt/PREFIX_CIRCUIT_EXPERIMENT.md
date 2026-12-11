# Prefix-Mobius circuit experiment — 2026-12-11

Independent deterministic phased reversible circuit; no external circuit or competition data copied. Source: prefix_circuit.py.

Reproduce: `python invsqrt/prefix_circuit.py --degrees 2,3,4,5 --out invsqrt.kmx` (NumPy required).

| degree | leaves | Q | CCX | Z_POW | all operations | proxy Q*(CCX+25*rotations) |
|---:|---:|---:|---:|---:|---:|---:|
|2|1845|30|394594|50924|483040|50030820|
|3|423|30|121964|33681|163853|28919670|
|4|164|30|80658|31176|114928|25801740|
|5|79|30|74096|32981|108553|26958630|

Selected degree 4 under the explicitly assumed 100 T per rotation proxy. No claim that this proxy equals official scoring. The degree-4 initial version independently computing each monomial had 331614 CCX, 31176 rotations and 365884 total operations. Shared trie computation reduces CCX to 80658.

Local test of selected circuit: all 3133452 valid inputs, zero phase errors, worst tolerance ratio 0.2735839100767672 at x=2814, minimum slack 3.1836080456965514e-11 turns. Symbolic Boolean cube replay checks each rotation predicate and restores all wires for all 4194304 bit assignments. Phase accumulation uses exact uint64 arithmetic; final tolerance comparison is float64. No measurement operations. Official kickmix parser, simulator and verifier have NOT been run; not a Kaggle PASS. KMX SHA256 fa00a2e749889f5e2a516cb6620c68153e1d1615bbbbd2c2f5a14fd21f5b7d9e.

CCX-only cost at Q=30 is already 2419740, above the 60127.786 public reference even without rotation pricing. The architecture is a correctness baseline, not a competitive candidate. Main bottleneck: 31176 rotations. Next: shared fixed-point arithmetic and phase output, and a width-aware coefficient lookup architecture.