# Benchmark comparison

[← Central index](../RESULTS_INDEX.md)

[Public frontier and source references](../../PUBLIC_FRONTIER.md).

[Original verifier CI](validation/official-verifier.md) · [Native Kickmix CI](validation/native-kickmix.md).

Use original verifier JSON for measured scores and distinguish single-shot, full 64-shot and actual leaderboard submission. Do not treat publicly reported scores as verified leaderboard ranks. Historical counts and proxy costs on result pages are not measured full scores.

## Current primary comparators — 2026-12-11

| Comparator | Standalone invsqrt cost | Evidence |
|---|---:|---|
| Our best full official PASS (INV-031) | 275031.59618394874 | [Run 48828473329](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48828473329) |
| Best previously identified public external measurement (ozertuu lineage, Q=36) | 60127.786384860774 | [December 10 external receipt](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/main/evals/2026-12-10-exp163-hybrid-chemistry.json); not independently reproduced or proved global record |

INV-031 improves the preceding confirmed best INV-028 by 1.4879%. It remains 4.5741 times the identified external cost; a further 78.1379% reduction would tie that reference. INV-029 full PASS but worse than the record. INV-030 full PASS but not better than INV-031; INV-032 full PASS but not better than INV-031; INV-033 full PASS but not better than INV-031; INV-034 full PASS but not better than INV-031. See [comparison policy](CONTRIBUTING.md).

## Full official receipts (2026-12-11)

| Candidate | Score | Q | Mean CCX | General rotations | Shots | Run |
|---|---:|---:|---:|---:|---:|---|
| INV-004 Walsh | 3843407.7276601694 | 30 | 1206 | 15326 | 200540928 | [48792143939](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48792143939) |
| INV-010 low-qubit Walsh | 2909038.5343747167 | 24 | 2688 | 13721 | 200540928 | [48799754292](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48799754292) |

INV-010 tested commit 13926e2a5bf75aa51339269346699110cf69d571; job 150034308787; official PASS, worst error/tolerance 0.9792101318492265 at x=14336; canonical KMB SHA-256 e6afc80f2d43654130cc68d2a686a861bd13165f0b6d4bf8926ffad403547c9b. Rotation epsilon 1.8857860187793563e-16. No leaderboard submission asserted. Other ongoing runs are not assigned full-protocol scores here.

## Additional completed 64-shot receipts

| Candidate | Score | Q | Mean Toffoli-like | General rotations | Shots | Run |
|---|---:|---:|---:|---:|---:|---|
| INV-009 | 3591838.1679683956 | 30 | 1206 | 13721 | 200540928 | [48799194595](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48799194595) |
| INV-011 | 2836056.712963741 | 24 | 3276 | 13334 | 200540928 | [48800641559](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48800641559) |
| INV-012 | 2722648.847706178 | 24 | 3276 | 12798 | 200540928 | [48802902891](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48802902891) |
| INV-014 | 1709670.004736603 | 89 | 9852 | 1249 | 200540928 | [48805888982](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48805888982) |

- INV-009: PASS; tested commit 363796530df652300806fcc567d903d074a3939b; job 150032336725; canonical KMB SHA-256 9e21d30bfe25b0af62dfe8f818f59ce9537c3851376ef31aa2db01bb90cabe0f.
- INV-011: PASS; tested commit 426a2fd3c29c6a7f7da7c4ea5ed73d34fa4e865b; job 150037411613; canonical KMB SHA-256 c524679cd1fda1e775a3da20bb460b6a697d97b98ed78680c5ebd33ce116bbc8.
- INV-012: PASS; tested commit 4ecaee31f24e85f0b9c3ad382956e98351c7cc90; job 150045435712; canonical KMB SHA-256 7d15d8d6b938ab3458a824183e2a21b5e9673730529ec3718d4d5796785fd86c.
- INV-014: PASS; tested commit a4c7ba81bf9d88bebc32e70832da2717dec86293; job 150055984254; canonical KMB SHA-256 a969c929b5db15cb2fc1e261e8ae037189224c27dd3c0f5d4de10c01f7c62262.

INV-014 has mean base T count 1; worst error/tolerance 0.625 at x=1; rotation epsilon 5.490335065304092e-14. No actual leaderboard submission asserted.

## INV-013 receipt

Full official PASS; score 2722648.847706178, Q=24, mean Toffoli-like 3276, general rotations 12798, base T=0, 200540928 shots. Same measured score and gate counts as INV-012, so no confirmed improvement from hybrid selection. [Run 48803734354](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48803734354), job 150048328472, tested commit 1193a5ce7e91b05509a415c3da4f52ff4d2ff0af; canonical KMB SHA-256 eb019ea3b93687255904887324a732ec9916304857c8178d7b59d6422817289c.

## INV-015 receipt

Full official PASS; score 1300359.0047366032, Q=89, mean Toffoli-like 5253, general rotations 1249, base T=1, 200540928 shots. Removed 4599 Toffoli versus INV-014, exact score reduction 409311, unchanged rotation epsilon 5.490335065304092e-14 and worst ratio 0.625. [Run 48809145042](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48809145042), job 150067534365, tested commit 5e72250aa658f63785630630f64d9b0ad399826b; canonical KMB SHA-256 b767527c6aeb0dee02314dd15aa31590277dc8b68534ca132c06503e08fe0d90.

## INV-016 receipt

Full official PASS; score 1214919.0047366032, Q=89, mean Toffoli-like 4293, general rotations 1249, base T=1, 200540928 shots. Removed 960 Toffoli versus INV-015, exact score reduction 85440, unchanged rotation epsilon 5.490335065304092e-14 and worst ratio 0.625. [Run 48809950776](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48809950776), job 150070349996, tested commit 5d83ab6721f193264f9317e08893dd5e2d44f495; canonical KMB SHA-256 8a7253862d001db7dd0f55e84df533a470744062f571277de2980f338dc7ce5e.

## INV-017 receipt

Full official PASS; score 1075993.3527318884, Q=83, mean Toffoli-like 3606, general rotations 1249, base T=1, 200540928 shots. Removed 687 Toffoli and six qubits versus INV-016; unchanged rotation epsilon 5.490335065304092e-14 and worst ratio 0.625. [Run 48810671251](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48810671251), job 150072877443, tested commit 1ed576a133a6014a438df7451152270a3313c404; canonical KMB SHA-256 ebaaa2963ce25ce3da474d623fa29c10e0b42fbf1919b161c3577ca97e4de446.

## INV-018 receipt

Full official PASS; score 652017.4663401165, Q=69, mean Toffoli-like 2658, general rotations 904, base T=1, 200540928 shots, worst error/tolerance 0.7533003413700022 at x=1060863; rotation epsilon 4.961356599358235e-14. [Run 48811404773](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48811404773), job 150075434331, tested commit c19520be64bca2b9120083507c8491a2aa55f71b; canonical KMB SHA-256 4d6b29266a3c3672ac9ebce9ed09e66a794a6cc0cf3b7e39ac9c7185ed7844be.

## INV-019 and INV-020 receipts

| Candidate | Score | Q | Mean Toffoli-like | General rotations | Shots | Run |
|---|---:|---:|---:|---:|---:|---|
| INV-019 | 515884.7255993583 | 79 | 3046 | 472 | 200540928 | [48812283318](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48812283318) |
| INV-020 | 445855.29898710357 | 79 | 3021 | 358 | 200540928 | [48813296062](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48813296062) |

Both full official PASS, base T=1, worst error/tolerance 0.7533003413700022 at x=1060863. INV-019 tested commit b5d041a7a6f6229f6c7658fe967bb0afc5b7e8c3; job 150078573471; rotation epsilon 9.502259249618314e-14; KMB SHA-256 f7c367f7ebddcf09b9520e77996b6d04bfb03bbe5d4f2b0dc7538b54b4e28315. INV-020 tested commit 2f98bd1c3d959c72a22f1191d7df03474a696547; job 150082142010; rotation epsilon 1.2528118340278896e-13; KMB SHA-256 85fdd1d28c5adcc821bc7f8d92915a561aa72ebfad8e2eaae459de08617d8e69. INV-020 removed 168 zero product predicates and folded 15 into existing wires. Exact 64-bit phase equivalence certified by the generators on all 2^22 inputs.

## INV-021 receipt

Full official PASS; score 413216.01604519127, Q=69, mean Toffoli-like 2723, general rotations 442, base T=1, 200540928 shots. Worst error/tolerance 0.7776336669921875 at x=1; rotation epsilon 9.199766085335709e-14. [Run 48814684765](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48814684765), job 150087069236, tested commit 492a38b4edee9a1cbdaae9a95abc109e00415d18; canonical KMB SHA-256 47fe183b06631c6da3da3c88dd43b542da7ed700f85c401daf2c652130393b63.

## INV-022 receipt

Full official PASS; score 383847.78491802793, Q=69, mean Toffoli-like 2646, general rotations 396, base T=1, 200540928 shots. Worst error/tolerance 0.7776336669921875 at x=1; rotation epsilon 1.0268425782117129e-13. Selected INV-021 before-erasure affine-span optimization; 28 single-wire, 88 affine-span and 316 zero-product rewrites before subsequent passes; 445 to 399 total phase instructions, including Clifford and T. [Run 48815715890](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48815715890), job 150090733498, tested commit 29f0c2b805c84131f538150b9a5c139a1cb758f5; canonical KMB SHA-256 7773dbbae1533922d0daf30fdf1407ca43f0d7da4ee969530bace0fd96c5e7c6.

## INV-023 and INV-024 receipts

INV-023: full PASS, 200540928 shots, score 383847.78491802793, Q=69, CCX=2646, R=396, T=1. Selected INV-022_centered, identical canonical KMB SHA-256 7773dbbae1533922d0daf30fdf1407ca43f0d7da4ee969530bace0fd96c5e7c6. No gain from new packing/compaction variants. [Run 48817519766](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48817519766), job 150097122969, tested commit f587f3d0866886eefc2487b8e7b146c36adec2a3.

INV-024: generator failure at strict improvement assertion, after exact phase comparison. Q=69, CCX=2646, R=396, T=1, proxy 391883.2889560868 equal to parent. No new KMX or official verifier verdict. [Run 48819109031](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48819109031), job 150102778746, tested commit d9fe0a417f52bee78ba9bb207347604f348a0122. No confirmed improvement.

## INV-025 receipt

Full official PASS; score 378525.5354086132, Q=69, mean Toffoli-like 2584, general rotations 394, base T=1, 200540928 shots. Worst error/tolerance 0.7776336669921875 at x=1; rotation epsilon 1.0320549770858841e-13. Selected orthogonal_False source, 61 measurement rank contractions, 77 virtual CCX, 385 virtual HMR, 1675 rank extensions, 909 rank replacements, 1614 physical HMR contractions, peak affine rank 69. [Run 48819967755](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48819967755), job 150105844796, tested commit 82cc819fe0c05e5fda90a16899db45132889424b; canonical KMB SHA-256 8b60dab4672f6f838129e0263ef40dbf4f316e936e80444dfb3b77d7da0fa9a4.

## INV-026 receipt

Full official PASS; score 301401.90430629294, Q=69, mean Toffoli-like 2316, general rotations 276, base T=1, 200540928 shots. Worst error/tolerance 0.8888168334960938 at x=1048576; rotation epsilon 7.302771748697703e-14. Selected rank_collected, h1=13,h2=14,k=25524, feasible interval [19661,31387], 195 product predicates removed, 224 feasible pairs. [Run 48821946189](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48821946189), job 150112888881, tested commit 496f33fdf37e01060a61ef45c875eb51db0536a3; canonical KMB SHA-256 381bb885aa9d7a44980b12737475ea942b01224a172681f646ab13bb3b397be5.

## INV-027 and INV-028 receipts

| Candidate | Score | Q | Mean Toffoli-like | General rotations | Shots | Run |
|---|---:|---:|---:|---:|---:|---|
| INV-027 | 298238.69971416926 | 69 | 2300 | 273 | 200540928 | [48823086089](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48823086089) |
| INV-028 | 279185.59618394874 | 67 | 2241 | 262 | 200540928 | [48824058062](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48824058062) |

Both full official PASS, base T=1. INV-027 selected rank_collected, h1=13,h2=14,d=2, 195 removed product predicates, changed 156 rows; worst ratio 0.875 at x=1048576; epsilon 8.3729285672342e-14; tested commit 640ca39812caede6fee48805bbad6d36dc8d47ba, job 150116930314, KMB SHA-256 788acf0c407a5a594463711076dc1c8aaf6835cbc6522ae0912424bc48e1d3ec. INV-028 selected rank_collected, ds=(2,3,4), cutoffs (13,14), widths (37,29,21), five feasible architectures, exact affine obstruction witnesses for 128 of 192 original rows; worst ratio 0.853334227696719 at x=16639; epsilon 1.1090872359054539e-13; tested commit e05048595ddc1d5ce0c3f37ac246b115621a2145, job 150120361837, KMB SHA-256 73749ca7d60d4ae0b120797afb36966c2770e0ae7111e3eecd32b712b31bf1ee.

## INV-029 receipt

Full official PASS; score 315312.9391822187, Q=78, CCX=3219, R=112, T=1, 200540928 shots. Selected rank_contraction, ds=(4,7), 2066 segments, widths (25,15), worst ratio 0.8998941555880838 at x=536064, epsilon 1.1079149750085196e-13. [Run 48826646013](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48826646013), job 150129547421, tested commit b2628c639bcff430e4a98a226053cdc02944116d, KMB SHA-256 f72d522e2caf78da7d76bf9ba872a86f0d8084f07797ff76ffdcc6e0d8763413. No new record.

## INV-031 receipt

Full official PASS; score 275031.59618394874, Q=67, CCX=2179, R=262, T=1, 200540928 shots. Worst error/tolerance 0.853334227696719 at x=16639; rotation epsilon 1.1090872359054539e-13. Selected contraction_collected, quadratic coefficient only, streamed address bits [0,1,6,7], resident [2,3,4,5], slice_rank=107, streamed_products=11, resident_products=11, scratch=15. [Run 48828473329](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48828473329), job 150136085734, tested commit 9977f32616ee8c7a1f56a16d8f25785d2c627f1e, canonical KMB SHA-256 dadebb08313681f920ee599b9858c2fb577e0920d606e9e0c4b2bebc286d95ee.

## INV-030 receipt

Full official PASS; score 276706.59618394874, Q=67, CCX=2204, R=262, T=1, 200540928 shots. Selected contraction_collected, quadratic architecture k=3 block rank decomposition, rank sums (168,168,119), same phase as INV-028. Worst ratio 0.853334227696719 at x=16639; epsilon 1.1090872359054539e-13. [Run 48827622011](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48827622011), job 150133054766, tested commit b472e4e36b596c2542b2e96c9adaa585198a2bd1, KMB SHA-256 d4340e7f51dbb6cf3cb8d7a8e7a5e9d87a333e6040a992b5d7390dc53d766594. Improved INV-028 but not INV-031.

## INV-032 receipt

Full official PASS; score 278804.07211754663, Q=72, CCX=2165, R=233, T=1, 200540928 shots. Selected contraction_collected, cap=22, linear and quadratic output-basis tensor lookups, rank sums 164 and 75, same phase as INV-028. Worst ratio 0.853334227696719 at x=16639; epsilon 1.247128136511712e-13. [Run 48829550202](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48829550202), job 150139903481, tested commit 5528a1b7aaab6f3560d5b516290e600541267906, KMB SHA-256 46593089161dbcbab79b466cfd083d1e93aa73e7c6bf000c5cb734168f2c5c0f. No new record.

## INV-033 receipt

Full official PASS; score 279020.07211754663, Q=72, CCX=2168, R=233, T=1, 200540928 shots. Selected contraction_collected, fully resident balanced split, exact minimum rank sum 70 (original 85), 22 monomial scratch slots, 63 distinct high forms. Worst ratio 0.853334227696719 at x=16639; epsilon 1.247128136511712e-13. [Run 48830489260](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48830489260), job 150143251842, tested commit 5a25069c38b43f7fcf9b4f7d51140e30e34297fa, KMB SHA-256 1e1bc61b8d43384787af60dd61e91ede131ae05e7fc38936f6ea9121e90f41c3. No new record.

## INV-034 receipt

Full official PASS; score 280294.3250279184, Q=73, CCX=2170, R=228, T=1, 200540928 shots. Selected contraction_collected, fully resident balanced split, minimum output basis sum 70, shared rank-one count 67, 61 high forms, 23 auxiliary slots. Worst ratio 0.853334227696719 at x=16639; epsilon 1.274477437751004e-13. [Run 48832467747](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48832467747), job 150150251526, tested commit f6585d5b52eee46bb1ccff0ee2f23eb7d58e351e, canonical KMB SHA-256 412f2234a4bcee2c09d3ead8a21921bef12aa57ade948dcb0fde2ec8b19000e2. No new record.

## INV-040 receipt

Full official PASS; score 4272340.252471607, Q=185, CCX=22876, R=32, T=1, 200540928 shots. Worst error ratio 0.5330700930891458 at x=257919, epsilon 1.720151579854378e-12. [Run 48843648357](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48843648357), job 150190029526, tested commit 5e2c9a4935c76e4ea43ec598939f3516300c1b36, canonical KMB SHA-256 0d42c4cd8c7f1a10599ce136968457de4b7d716f42e4e1df04bdef82fccbc000. Forward stage CCX: normalize 135, seed 3720, residual 4798, correction 2606, output integer 50; phase roundtrip 258. No new record.

## INV-041 receipt

Full official PASS; score 1424529.944211655, Q=149, CCX=9340, R=32, T=1, 200540928 shots. Worst error ratio 0.7470375970208466 at x=1007487; epsilon 1.1029288471437154e-12. [Run 48844280247](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48844280247), job 150192296649, tested commit 0f85a055b25bb7df1e50da7037216f222f2978f9, canonical KMB SHA-256 11cac54cc678e5c900606291b8823c331bf1bd5762bf754e0d41b4c00f0055a5. Selected h=22,g=14, residual width16, second accumulator16, signed correction width11, removed 5780 CCX via exact HMR erasure. No incumbent improvement.

## INV-042 receipt

Full official PASS; score 487439.33170280367, Q=99, CCX=4620, R=43, T=1, 200540928 shots. Worst error ratio 0.8875911666344048 at x=1053030; epsilon 4.770254935303178e-13. [Run 48845542485](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48845542485), job 150196787737, tested commit 7fd81c4ab2c16f9c2b5a105a3cffe0dd8f3ee83d, canonical KMB SHA-256 c0e818309c93c715cc288442737e7a68b2e83252a4bf4e5455dbd0fa25c26a66. Selected split k=6,p=6,d1=2,d2=3, 3598 CCX eliminated by replay. No incumbent improvement.

## INV-043 receipt

Full official PASS; score 489111.0355712073, Q=89, CCX=5192, R=43, T=1, 200540928 shots. Worst error ratio 0.8875911666344048 at x=1053030; epsilon 4.770254935303178e-13. [Run 48846847823](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48846847823), job 150201485159, tested commit 6c39bae56a668a67d5c5975d563d6de4e002c171, canonical KMB SHA-256 9d201f6200297751d6e47166b973a88a31d32a622feb9186a880bfcf2e5c62b5. Selected split k=6,p=6,d1=2,d2=3, minspace orientation, 2272 CCX eliminated by replay. Width reduced 99->89 but score worse than INV-042 and INV-031.

## INV-044 receipt

Full official PASS; score 472913.0355712073, Q=89, CCX=5010, R=43, T=1, 200540928 shots. Worst error ratio 0.8875911666344048 at x=1053030; epsilon 4.770254935303178e-13. [Run 48847648855](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48847648855), job 150204340975, tested commit 1961da8f39cd7c6d1a1777f4b723fb38727abbae, canonical KMB SHA-256 ea34987fd571332e5d7a29a21d412a4aab5e620652842d186f669425dcc2f997. Selected split k=6,p=6,d1=2,d2=3, extra=0, space orientation, low placement, 2454 CCX eliminated by replay. 182 fewer CCX than INV-043 at the same width, no incumbent improvement.

## INV-045 receipt

Full official PASS; score 373239.4284004823, Q=76, CCX=4458, R=65, T=1, 200540928 shots. Worst error ratio 0.7346986207808262 at x=1060639; epsilon 7.421169165732438e-13. [Run 48848806541](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48848806541), job 150208358142, tested commit 008e87ac615f4479d07980d105e9414b48db0e4d, canonical KMB SHA-256 fffa1dd7ffa30c4ae17210055cc6aaa28de6eaad22b08174b867f71e6339659e. Selected k6,p5,d1=2,d2=3,t15 direct/fused; 2184 local CCX erasures. No incumbent improvement.

## INV-046 receipt

Full official PASS; score 371825.66126612754, Q=83, CCX=4173, R=43, T=1, 200540928 shots. Worst error ratio 0.8717648495830754 at x=788464; epsilon 3.3009892215472246e-13. [Run 48849588789](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48849588789), job 150211133082, tested commit 98a93c02b204b52daccbbd2ba56bb170c9c56ca6, canonical KMB SHA-256 6dabe6c076140e065d1671df2c0c56e5d7545d8447be1a2625a4103c4449e757. Selected split k7,p4,d1=1,d2=2, hybrid, low load split3, shared correction split4, 74 deferred outcome bits, 1800 additional CCX erasures. Best post-reset full PASS, not incumbent improvement.

## INV-047 receipt

Full official PASS; score 323808.4153608657, Q=67, CCX=4227, R=87, T=1, 200540928 shots. Worst error ratio 0.4824537700528286 at x=796671; epsilon 7.565046945017236e-13. [Run 48850999508](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48850999508), job 150216069778, tested commit f80d55e2e68284d3aa4cd317fdb3c98da6f004bd, canonical KMB SHA-256 9d8eac7b00c0d1a34a9d224dbefdcae43a138c770acc83b57229d99635357833. Selected k7,p5,d1=2,d2=3,t13, low weight blocks [0,9), [9,15), guard high accumulator, direct arithmetic, load split3, 1776 additional CCX erasures. Best post-reset full PASS, not incumbent improvement.

## INV-048 receipt

Full official PASS; score 328329.68251775176, Q=79, CCX=3624, R=76, T=1, 200540928 shots. Worst error ratio 0.7346986207808262 at x=1060639; epsilon 6.347052575955374e-13. [Run 48851683830](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48851683830), job 150218507341, tested commit 8a4f65063746c69c4097c2244e929441748ece45, canonical KMB SHA-256 752f402c0438ce01e938b88ceb8162554eb030c913050d5f1c2a4b8775a5ac51. Selected k6,p5,d1=2,d2=3,t15, digit=0 (no streaming), cyclic phase, guard, buffer, load split3, 2112 additional CCX erasures. No incumbent improvement; worse than INV-047.

## INV-049 receipt

Full official PASS; score 323540.4153608657, Q=67, CCX=4223, R=87, T=1, 200540928 shots. Worst error ratio 0.4824537700528286 at x=796671; epsilon 7.565046945017236e-13. [Run 48852906088](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48852906088), job 150222866019, tested commit d8513117521bfb723328b6cd9867ee673e9ff89e, canonical KMB SHA-256 f5853d7de846f65c7f1b12905d08342c84417498033d81dfdee3de3c7c62aa5f. Selected k7,p5,d1=2,d2=3,t13, g=0 (no extended address), direct, width9, load split3, 1778 additional CCX erasures. Best post-reset full PASS, not incumbent improvement.

## INV-050 receipt

Full official PASS; score 317996.21912049723, Q=73, CCX=3723, R=90, T=1, 200540928 shots. Worst error ratio 0.7346986207808262 at x=1060639; epsilon 5.359733286362316e-13. [Run 48853957277](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48853957277), job 150226575332, tested commit 1230347ff934da9cc93cfb4ef1c02a2082b2a0bf, canonical KMB SHA-256 dbd7abacf8da55564b7fb98e2a0c94945b43903da0fdedaae0178e9c4f36432a. Selected k6,p5,d1=2,d2=3,t15, g=0, buffer, width9, load split3, positive-two policy, 1789 additional CCX erasures. Best post-reset full PASS, not incumbent improvement.

## INV-051 receipt

Full official PASS; score 318209.3412890594, Q=66, CCX=4174, R=90, T=1, 200540928 shots. Worst error ratio 0.8766992387531214 at x=1097727; epsilon 2.448533509591617e-13. [Run 48855233507](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48855233507), job 150231102510, tested commit 2e92e0697a48546225cc583f26bae2c4424a7b60, canonical KMB SHA-256 24134a396d885188e5e68da81153720abbbae83e614e7c21fd225d18223a16a3. Selected k6,p5,d1=2,d2=3,t15, negative-two, direct, two-digit chunks, block width9, load split3, 1598 local CCX erasures. Seven fewer qubits than INV-050 but 451 more CCX; slightly worse official score. No incumbent improvement.

## INV-052 receipt

Full official PASS; score 358830.3661143683, Q=81, CCX=3892, R=76, T=1, 200540928 shots. Worst error ratio 0.8197263474354016 at x=1060831; epsilon 4.312464583279233e-13. [Run 48856099431](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48856099431), job 150234165417, tested commit 1492f9f2205b9f961604355dc39a5a6e836e5f8e, canonical KMB SHA-256 53be601508dea83ccd7ef801903c375f83ae10e1498ec2e36756107c1ad66a01. Selected k6,p5,d1=2,d2=3,t15, binary high slope, buffer, load split3, 1468 additional CCX erasures. No incumbent improvement.

## INV-053 receipt

Full official PASS; score 339401.9413170064, Q=71, CCX=4120, R=94, T=1, 200540928 shots. Worst error ratio 0.623438383368189 at x=937983; epsilon 5.629042346644257e-13. [Run 48857038810](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48857038810), job 150237501912, tested commit 838aa5a2e06ae61e74a25b3f51504ec648a20b63, canonical KMB SHA-256 61820254ce32c1962d6ca93a0776c79b6da93ee36db582d12d33ab0d46fe97f1. Selected k7,p5,d1=2,d2=3,t13, group4, two blocks of widths 10 and 16, total bias510, buffer, signed high slope, rank3 loading, 1567 local CCX erasures. Improved INV-052 but not incumbent or best low-rotation INV-050.

## INV-054 receipt

Full official PASS; score 457893.68504716473, Q=88, CCX=4672, R=75, T=1, 200540928 shots. Worst error ratio 0.8268293885685092 at x=1060863; epsilon 4.197717927907421e-13. [Run 48858199195](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48858199195), job 150241624663, tested commit 78921abf48686cec674037b5509a37bf1cd4b619, canonical KMB SHA-256 024746631382ca102b4390fb841b0165ee85a83ff8479977d3248f6e5c277680. Selected k6,p5,d1=2,d2=3,delta=-2, square16, linear23, quadratic17, direct, chunk4, rank3, 2398 CCX erasures. No incumbent improvement.

## INV-055 receipt

Full official PASS; score 425293.1497716434, Q=86, CCX=4433, R=73, T=1, 200540928 shots. Worst error ratio 0.7658181240212272 at x=1052671; epsilon 5.854827013535318e-13. [Run 48858847370](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48858847370), job 150243939453, tested commit cbaffd17e40fd1bbc9619d09a4ccbe7152d4c117, canonical KMB SHA-256 4e97a866368e2782a989feb0771889f032dd9571aaf2bfc8fdbbdb3a97b3e1a2. Selected k6,p5,d1=2,d2=3,delta=-2, square14, linear23, quadratic15, buffer, chunk4, rank3, 2340 CCX erasures. No incumbent improvement.

## INV-056 receipt

Full official PASS; score 365121.52385494683, Q=79, CCX=4121, R=69, T=1, 200540928 shots. Worst error ratio 0.8989497775608764 at x=51328; epsilon 1.7819622389337583e-13. [Run 48860229729](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48860229729), job 150248849391, tested commit 81a8cc5d6f3d7c6a854ac9a09b66325ebad01a6d, canonical KMB SHA-256 0d1691a366fbe6dd2db3c808e69d8a16e249fc0befa176bd954c881700cabf68. No incumbent improvement; polynomial architecture paused.

## INV-057 receipt

Full official PASS; score 361181.36625569, Q=79, CCX=4088, R=69, T=1, 200540928 shots. Worst error ratio 0.6631022798039973 at x=1036280; epsilon 5.981071203199729e-13. [Run 48861278304](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48861278304), job 150252538213, tested commit afe12d1764198fbee0653204a3cfdc84d00c13b3, canonical KMB SHA-256 7ad156a44ee921ddb29f27f77f7c70277e993a06605bc77a8eabd9aa8f2e33b1. No incumbent improvement; polynomial architecture paused.

## INV-058 receipt (corrected run)

Full official PASS; score 693874.62529822, Q=113, CCX=5912, R=33, T=1, 200540928 shots. Worst error ratio 0.7834293726636113 at x=1398302; epsilon 9.501662829551101e-13. [Run 48866010411](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48866010411), job 150269369288, tested commit 3b2e62417c78afee1e4c3e2fd89240ccd13db057, canonical KMB SHA-256 3430f840ef180b915ee10725425d57b5492a9dbb4cd2f50e7485f9020dd7a491. Selected k5, root_clean8, division_clean4, 2264 erasures. Actual root standalone roundtrip CCX by (Q,clean)=(32,0):334, (34,2):288, (36,4):250, (40,8):198, all 4194304 basis states. Main peak is numerator correction, not root/divider; no incumbent improvement.

## INV-059 receipt (corrected run)

Full official PASS; score 535141.3077913135, Q=102, CCX=5018, R=33, T=1, 200540928 shots. Worst error ratio 0.7834293726636113 at x=1398302; epsilon 9.501662829551101e-13. [Run 48866794453](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48866794453), job 150272192582, tested commit fc8b29ca30520db7bb23ccd265f349beecf873df, canonical KMB SHA-256 0fec588e0988d29b4c680aad47e965c4d66501ac757912ce5045137864578a4f. Selected k5, root_clean0, division_clean0, group0 (no streaming), cyclic phase, 1606 erasures. 22.88% lower score than INV-058, no incumbent improvement; numerator peak still Q102.

## INV-060 receipt

Full official PASS; score 503101.907306666, Q=92, CCX=5236, R=33, T=1, 200540928 shots. Worst error ratio 0.8698962893907762 at x=928571; epsilon 5.201783152506368e-13. [Run 48867524527](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48867524527), job 150274781533, tested commit 284654f9989a8f60b06ce2912fb16391e043cc99, canonical KMB SHA-256 02e3cad8e2e0a8cbefaa796aae73561338bc5122ae8d567f16b59b1829bd15d2. Selected B15 FP4 k5, direct, group0, root/div clean0, 1270 erasures. 5.99% lower than INV-059; 10 fewer qubits, 218 more CCX, still worse than incumbent. Numerator peak Q92.

## INV-061 receipt

Full official PASS; score 443332.9173820284, Q=82, CCX=5174, R=33, T=1, 200540928 shots. Worst error ratio 0.8698962893907762 at x=928571; epsilon 5.201783152506368e-13. [Run 48868620760](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48868620760), job 150278693496, tested commit 1ec712ff2fd3aabc45128b52c59c522e3822ae95, canonical KMB SHA-256 3709a6392839ad769d370619b8be493ea79e3c14c4456350e3de868c71081c45. No incumbent improvement; pause this architecture in favor of attributed frontier reproduction.

## External v155 independent reproduction (not own improvement)

Full official PASS 62993.53111006195, Q39, mean CCX1376.3750132092737, max1490, R33, T1, epsilon 2.0078976789777427e-13, worst ratio .9996661710609854 x89, 200540928 shots. [Run 48871521285](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48871521285), job 150291696325, tested commit 4800e2bbda97ee884ada8157c28cc471bad145c4, KMB SHA-256 b4ba2126a1ac435af2ab4e8e8394eb79bdf9dfae1ccb2aad06e5fad177e47608, pinned source SHA-256 5d34399e677402091cd18505637c88711dcce9a64ad66e594f1dd1e8651ef405. Attribution Syed Asad Ali / ThemBones / Quantum 2026; separate from own record INV-031. Ozertuu reference 60127.786384860774 still unavailable as pinned artifact.

## INV-063 Gaussian receipt — no gate improvement

Full official PASS 62993.532106546816, Q39, mean CCX1376.3750387601676, max1490, R33, T1, 200540928 shots, epsilon 2.0078976789777427e-13, worst ratio .9996661710609854 x89. Run [48874172240](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48874172240), job 150298336049, tested commit 4dd876682c198da6c58c67e9beb80d8a3bc27a26. Candidate canonical KMB SHA-256 b4ba2126a1ac435af2ab4e8e8394eb79bdf9dfae1ccb2aad06e5fad177e47608 IDENTICAL to v155; 516 symbolic branch recoveries, 17 deterministic final wires, no gate rewrites. Score differences from baseline are measurement sampling, not optimization. Other variants still running when checked.

## INV-064 packing receipt — no width improvement

Both variants full official PASS, 200540928 shots each, tested commit d880d643ab72d7a6eeee44dcdcec3e5305ab1336, [run 48875138392](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48875138392). No reduction in physical Q or static Toffoli. Compare independently reproduced v155 62993.53111006195 and external 60127.786384860774. Small score variation is measurement sampling, not optimization.

- evaluate (v155, duplicate): job 150301725009; score 62993.53407715204, Q39, mean CCX 1376.3750892885068, max 1490, R33, T1, eps 2.0078976789777427e-13, worst 0.9996661710609854 at x89, KMB 5bd58581fc19fe1b1bd8a97e03d1060a74d991a173798893d51c8f918b8d67a6; packing {"zero_allocations":1252,"alias_merges":428,"alias_copies":428,"zero_releases":1252,"final_swaps":14}; ops 25478.
- evaluate (v155, zero): job 150301725383; score 62993.547002089734, Q39, mean CCX 1376.3754206971655, max 1490, R33, T1, eps 2.0078976789777427e-13, worst 0.9996661710609854 at x89, KMB 9a0eae8baa892c21c9e5fb3386f3babfe4bfb69bb77902177de7954067061f60; packing {"zero_allocations":1252,"zero_releases":1252,"final_swaps":3}; ops 24611.

## INV-065 structured scope receipts — no gate improvement

Both variants full official PASS, 200540928 shots each, same original KMB SHA-256 b4ba2126a1ac435af2ab4e8e8394eb79bdf9dfae1ccb2aad06e5fad177e47608. [Run 48875678968](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48875678968), tested commit cfd4460b93f7a897431aa0618a8bdcb02dc2c3d3. Q39, R33, T1, max CCX1490, eps2.0078976789777427e-13, worst ratio .9996661710609854 x89. Scoped-wide job150303609006 score62993.512501037665 mean CCX1376.3745360548048; scoped job150303609588 score62993.54190706495 mean CCX1376.3752900555044. Both recovered 611 branch values, joined327 scopes, no rewrites. No improvement, differences sampling only.

## INV-066 phase refit receipts — unchanged circuit

Both lanes full official PASS, 200540928 shots each, tested commit a48273e5b21ab16aa555eca7b0ca50b4e1531c68, [run 48876352886](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48876352886). Original and candidate KMB SHA-256 b4ba2126a1ac435af2ab4e8e8394eb79bdf9dfae1ccb2aad06e5fad177e47608. Q39, R33, T1, max CCX1490, epsilon 2.0078976789777427e-13, worst ratio .9996661710609854 x89. Snap job150306000441 score62993.51951804917, mean CCX1376.3747159781767; Margin job150306000016 score62993.53581925029, mean CCX1376.3751339576927. Exact full-domain phase reconstruction for 3133452 inputs, 3133447 distinct words, two marker seeds and independent original replay. Base integer margin38906787; LP relaxed margin38906787.973637104 (numerical, not rigorous dual certificate), rounded alternative38906786. No tested snap improved proxy; selected original. No improvement, differences sampling only. Do not repeat this angle-only fit unless phase basis changes.

## INV-067 affine collapse receipt — unchanged circuit

Full official PASS 62993.53045001714, Q39, mean CCX1376.3749962850477, max1490, R33, T1, 200540928 shots, eps2.0078976789777427e-13, worst ratio .9996661710609854 x89. [Run 48877897895](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48877897895), job150311379026, tested d21af557a78a344f4b60185575aa82ff91dd9d87, canonical KMB b4ba2126a1ac435af2ab4e8e8394eb79bdf9dfae1ccb2aad06e5fad177e47608 unchanged. 444 pairs examined, zero collapsed, no improvement.

## INV-068 direct fusion receipt — fewer total operations, same charged resources

Full official PASS 62993.50787916816, Q39, mean CCX1376.3744175453303, max1490, R33, T1, 200540928 shots, eps2.0078976789777427e-13, worst ratio .9996661710609854 x89, reaction depth1276. [Run 48878886834](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48878886834), job150314847110, tested 3207ae15ac9faeed45aaafb945eb09501336123c, KMB SHA-256 cc0d7c6f29e5611396f332c4d7ae2a4cd03f33de82b9d51842b10070a2f13e4e. Actual 44 fused carries out of 1032 clean starts; 352 operations replaced by132, total24608->24388 (-220). No charged cost or physical width improvement; score difference is sampling (no claim of record). Packed lane still full64 running at check.

## INV-068 packed fusion receipt

Full official PASS 62993.525809672596, Q39, mean CCX1376.3748773018542, max1490, R33, T1, 200540928 shots, eps2.0078976789777427e-13, worst ratio .9996661710609854 x89. [Run 48878886834](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48878886834), job150314846550, tested 3207ae15ac9faeed45aaafb945eb09501336123c, KMB SHA-256 6334125e0de428324b8bb4be696e31ed9a26b364b252aef6532e3734287c9954. 44 fused carries, 1208 zero allocations/releases, 3 final swaps, 24391 total operations, same Q and charged resources. Both variants full PASS. No score improvement beyond sampling variation.

## INV-069 predicate receipts — unchanged circuit

Both lanes full official PASS, 200540928 shots each, tested commit 8e9680b1aeb6a72e4ef1d58beb853cfcc6ab90f8, [run 48880218837](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48880218837). Predicate job150319486587 score62993.49835052471, mean CCX1376.3741732211392; phase job150319486895 score62993.54092691589, mean CCX1376.3752649234773. Q39, max1490, T1, R33, eps2.0078976789777427e-13, worst ratio .9996661710609854 x89, both original hash b4ba2126a1ac435af2ab4e8e8394eb79bdf9dfae1ccb2aad06e5fad177e47608. 552 predicate CCX examined, 13 CCZ examined, no rewrites. Observer-only update reran both (48881172102), full PASS unchanged. Sampling differences not improvements.

## INV-070 interval lending receipts — no peak-width reduction

Both lanes full official PASS, 200540928 shots each, tested 9a16cd978fb36edb99eac4d9ddf6534c64cec511, [run 48881172245](https://github.com/555tery/verifiable-quantum-circuit-compilation/actions/runs/48881172245). Baseline lane job150322822628 score62993.52054409409, mean CCX1376.3747422870208, Q39, KMB original b4ba2126a1ac435af2ab4e8e8394eb79bdf9dfae1ccb2aad06e5fad177e47608. Fused lane job150322822138 score62993.52381184101, mean CCX1376.3748260754035, Q39, KMB same as INV-068 direct fusion cc0d7c6f29e5611396f332c4d7ae2a4cd03f33de82b9d51842b10070a2f13e4e. Both max1490, T1, R33, eps2.0078976789777427e-13, worst ratio .9996661710609854 x89. Estimated peak cuts 4299 original / 4257 fused; 1200 intervals tested for target38 in each, no endpoint proofs. Targets37 and36 found 2/3 original and 1/2 fused intervals, none lowered peak. Selection falls back to baseline/fused baseline. No charged-resource gain.
