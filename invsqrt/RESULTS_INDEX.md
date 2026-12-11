# Invsqrt research wiki — central index

Canonical navigation for benchmark I, branch task-1-invsqrt. Detailed results, experiments and validation records are separate pages; new work belongs here rather than in issue comments.

## Results

| ID | Page | Classification |
|---|---|---|
| INV-001 | [Exact affine phase frontier](wiki/results/INV-001.md) | Certified restricted lower bound |
| INV-002 | [Higher-degree prefix-phase frontier](wiki/results/INV-002.md) | Certified restricted frontier |
| INV-003 | [Prefix-Möbius circuit](wiki/results/INV-003.md) | Complete circuit |
| INV-004 | [Walsh phase synthesis](wiki/results/INV-004.md) | Complete circuit |
| INV-005 | [Normalized polynomial and heterogeneous precision](wiki/results/INV-005.md) | Certified classical datapath |
| INV-006a | [Reversible paired normalization](wiki/results/INV-006a.md) | Reversible component |
| INV-006b | [Chebyshev correction](wiki/results/INV-006b.md) | Certified classical datapath |

| INV-007a | [Affine Walsh relabeling obstruction](wiki/results/INV-007a.md) | Exact structural limitation |
| INV-007b | [Adaptive Chebyshev partition](wiki/results/INV-007b.md) | Certified classical datapath |
| INV-007c | [Triangular bitwise polynomial translation](wiki/results/INV-007c.md) | Exact recurrence and certified classical datapath |

| INV-008 | [Heterogeneous translation and split constant phase](wiki/results/INV-008.md) | Certified classical datapath and exact phase factorization |

| INV-009 | [Interval-centered Walsh phase synthesis](wiki/results/INV-009.md) | KMX generator; [Full official PASS](wiki/BENCHMARKS.md) |

| INV-010 | [Borrowed-bit prefix synthesis and qubit/Toffoli tradeoff](wiki/results/INV-010.md) | Exact reversible synthesis; [Full official PASS](wiki/BENCHMARKS.md) |

| INV-011 | [Joint dyadic partition and global parity synthesis](wiki/results/INV-011.md) | Exact structural identities; [Full official PASS](wiki/BENCHMARKS.md) |

| INV-012 | [Parity-anchor elimination and absolute slack optimization](wiki/results/INV-012.md) | Exact interval certificate; [Full official PASS](wiki/BENCHMARKS.md) |

| INV-013 | [Hybrid XOR/AND parity synthesis](wiki/results/INV-013.md) | Exact phase identities and KMX compiler; [Full official PASS; equal score](wiki/BENCHMARKS.md) |

| INV-014 | [Normalized quadratic arithmetic phase architecture](wiki/results/INV-014.md) | Analytical certificate; arithmetic KMX generator; [Full official PASS](wiki/BENCHMARKS.md) |

| INV-015 | [Full operational algebra and certified measurement erasure](wiki/results/INV-015.md) | Exact operational model and universally corrected synthesis; [Full official PASS](wiki/BENCHMARKS.md) |

| INV-016 | [Split-address quadratic span and measurement QROM erasure](wiki/results/INV-016.md) | Exact algebraic rewrite; [Full official PASS](wiki/BENCHMARKS.md) |

| INV-017 | [Boolean basis change and complementary prefixes](wiki/results/INV-017.md) | Exact algebraic rewrite and workspace reuse; [Full official PASS](wiki/BENCHMARKS.md) |

| INV-018 | [Weighted Boolean monomial filtration and square compression](wiki/results/INV-018.md) | Exact minimax error within restricted family; arithmetic KMX; [Full official PASS](wiki/BENCHMARKS.md) |

| INV-019 | [Exact phase compression by Boolean carry identities](wiki/results/INV-019.md) | Exact algebraic identity and restricted synthesis; [Full official PASS](wiki/BENCHMARKS.md) |

| INV-020 | [Support quotient and weighted carry synthesis](wiki/results/INV-020.md) | Exact algebraic identities and restricted dynamic program; [Full official PASS](wiki/BENCHMARKS.md) |

| INV-021 | [Affine residual folding and heterogeneous precision](wiki/results/INV-021.md) | Exact algebraic identity and rational error certificate; [Full official PASS](wiki/BENCHMARKS.md) |

| INV-022 | [Affine-span quotient and global phase collection](wiki/results/INV-022.md) | Exact algebraic rewrite; [Full official PASS](wiki/BENCHMARKS.md) |

| INV-023 | [Orthogonal idempotents and live-register quotient](wiki/results/INV-023.md) | Exact algebraic identities; [Full PASS, unchanged INV-022](wiki/BENCHMARKS.md) |

| INV-024 | [Dynamic affine-basis register synthesis](wiki/results/INV-024.md) | Exact rank transitions; generator found no strict gain; [negative receipt](wiki/BENCHMARKS.md) |

| INV-025 | [Measurement-based rank contractions](wiki/results/INV-025.md) | Exact algebraic rewrite; [Full official PASS](wiki/BENCHMARKS.md) |

| INV-026 | [Signed joint dyadic filtration and exact interval feasibility](wiki/results/INV-026.md) | Exact restricted feasibility theorem; [Full official PASS](wiki/BENCHMARKS.md) |

| INV-027 | [Row-local compensation and common dyadic lattice](wiki/results/INV-027.md) | Exact restricted feasibility and divisibility theorems; [Full official PASS](wiki/BENCHMARKS.md) |

| INV-028 | [Joint coefficient lattice synthesis](wiki/results/INV-028.md) | Exact restricted intercept feasibility and linear obstruction; [Full official PASS](wiki/BENCHMARKS.md) |

| INV-029 | [Adaptive affine approximation and joint lookup](wiki/results/INV-029.md) | Exact local feasibility; square-free architecture; [Full PASS, no record improvement](wiki/BENCHMARKS.md) |

| INV-030 | [Block ANF rank factorization of QROM](wiki/results/INV-030.md) | Exact local rank decomposition; [Full official PASS](wiki/BENCHMARKS.md) |

| INV-031 | [Global ANF slices and streamed monomial controls](wiki/results/INV-031.md) | Exact global slice factorization; [Full official PASS](wiki/BENCHMARKS.md) |

| INV-032 | [Output-space basis optimization of mixed tensor](wiki/results/INV-032.md) | Exact mixed tensor factorization; [Full PASS, no record improvement](wiki/BENCHMARKS.md) |

| INV-033 | [Exact minimum rank basis and batched forms](wiki/results/INV-033.md) | Exact restricted optimum; [Full PASS, no record improvement](wiki/BENCHMARKS.md) |

| INV-034 | [Shared rank-one extraction beyond the matrix space](wiki/results/INV-034.md) | Exact decrement theorem; constructive CP upper bound; [Full PASS, no record improvement](wiki/BENCHMARKS.md) |

| INV-035 | [Resource barrier and reversible phase-coordinate recoding](wiki/results/INV-035.md) | Analytical architecture reset; exact encoding theorem; no full circuit yet |

| INV-036 | [Cyclic phase extraction from compact normalized coordinates](wiki/results/INV-036.md) | Structural encoding and phase-extraction theorem; proved component resource upper bounds |

| INV-037 | [Reversible affine prefix codes and exact dyadic partition barrier](wiki/results/INV-037.md) | Structural encoding and optimal restricted partition theorems; exact full normalized-domain certificate |

| INV-038 | [Newton residual recoding with a short overlapping word](wiki/results/INV-038.md) | Structural reduction; rational bounds and exact full-domain experiments; no complete circuit |

| INV-039 | [Modular Newton anchor and two-precision recoding](wiki/results/INV-039.md) | Structural reconstruction and modular Horner lemmas; exact full-domain experiments; no complete circuit |

| INV-040 | [Complete reversible modular Newton reference](wiki/results/INV-040.md) | End-to-end circuit; signed modular residual theorem; [Full PASS, no record improvement](wiki/BENCHMARKS.md) |

| INV-041 | [Double dyadic Newton product window](wiki/results/INV-041.md) | Structural window theorem; exact full-domain tests; [Full PASS, no record improvement](wiki/BENCHMARKS.md) |

| INV-042 | [Correlated Horner windows and split phase accumulator](wiki/results/INV-042.md) | Exact intercept feasibility and split phase theorem; full-domain experiment; [Full PASS, no record improvement](wiki/BENCHMARKS.md) |

| INV-043 | [Direct controlled-add product windows](wiki/results/INV-043.md) | Structural controlled-adder theorem; exhaustive macro experiments; [Full PASS, no record improvement](wiki/BENCHMARKS.md) |

| INV-044 | [Hybrid clean/borrowed carry network](wiki/results/INV-044.md) | Structural arithmetic tradeoff; exhaustive macro experiments; [Full PASS, no record improvement](wiki/BENCHMARKS.md) |

| INV-045 | [Split variable slope and fine-grid phase](wiki/results/INV-045.md) | Structural split theorem; exact full-domain experiments; [Full PASS, no record improvement](wiki/BENCHMARKS.md) |

| INV-046 | [Deferred joint lookup erasure](wiki/results/INV-046.md) | Structural shared-correction theorem; exact prefix resource counts; [Full PASS, no record improvement](wiki/BENCHMARKS.md) |

| INV-047 | [Independent weight-block phase accumulation](wiki/results/INV-047.md) | Exact block decomposition; exhaustive small tests; combined deferred split-slope circuit; [Full PASS, no record improvement](wiki/BENCHMARKS.md) |

| INV-048 | [Streamed coefficient digits and cyclic scale phase](wiki/results/INV-048.md) | Exact digit decomposition and phase-width theorem; finite experiments; [Full PASS, no record improvement](wiki/BENCHMARKS.md) |

| INV-049 | [Exact partial evaluation on an extended address](wiki/results/INV-049.md) | Structural partial-evaluation identity; exhaustive small tests; [Full PASS, no record improvement](wiki/BENCHMARKS.md) |

| INV-050 | [Table-addressed signed radix-four product](wiki/results/INV-050.md) | Exact signed digit theorem; exhaustive macro experiments; [Full PASS, no record improvement](wiki/BENCHMARKS.md) |

| INV-051 | [Signed inner window and exact truncation defect](wiki/results/INV-051.md) | Structural defect identity; exact full-domain refit; [Full PASS, no record improvement](wiki/BENCHMARKS.md) |

| INV-052 | [Local modified Booth outer window](wiki/results/INV-052.md) | Structural local digit and one-sided defect; exact full-domain refit; [Full PASS, no record improvement](wiki/BENCHMARKS.md) |

| INV-053 | [Biased independent Booth block phase](wiki/results/INV-053.md) | Exact signed-block decomposition and bias cancellation; exhaustive bounds; [Full PASS, no record improvement](wiki/BENCHMARKS.md) |

| INV-054 | [Separate linear and symmetric truncated-square phases](wiki/results/INV-054.md) | Structural removal of Horner slope; exact full-domain fits; [Full PASS, no record improvement](wiki/BENCHMARKS.md) |

| INV-055 | [Midpoint-folded triangular square](wiki/results/INV-055.md) | Reuse INV-021 folding in independent square architecture; eight exact full-domain fits; [Full PASS, no record improvement](wiki/BENCHMARKS.md) |

| INV-056 | [Lattice-constrained folded slope](wiki/results/INV-056.md) | Common zero digit theorem; ten exact full-domain fits; [Full PASS, no record improvement](wiki/BENCHMARKS.md) |

| INV-057 | [Joint slope and curvature lattice](wiki/results/INV-057.md) | Exact common-zero shift; seven full-domain fits; [Full PASS, no record improvement](wiki/BENCHMARKS.md) |

| INV-058 | [In-place nonrestoring root and division reference](wiki/results/INV-058.md) | Compact root, exact centered numerator model, gate tests; [Full PASS, no record improvement](wiki/BENCHMARKS.md) |

| INV-059 | [Recycled numerator and streamed zero-feed divider](wiki/results/INV-059.md) | Exact sign-history congruence; reusable quotient tail; [Full PASS, no record improvement](wiki/BENCHMARKS.md) |

| INV-060 | [Interval numerator refit and narrow coefficient](wiki/results/INV-060.md) | Exact bias intersection; full-domain fit; [Full PASS, no record improvement](wiki/BENCHMARKS.md) |

| INV-061 | [Exact split signed residual](wiki/results/INV-061.md) | Exact residual decomposition; full-domain checks; [Full PASS, no record improvement](wiki/BENCHMARKS.md) |

| INV-062 | [Attributed frontier reproduction and reachable rewrite](wiki/results/INV-062.md) | Source-rebuild and public artifact hash pins; direct optimization; official evaluation pending |

| INV-063 | [Affine frontier rewrite and symbolic branch recovery](wiki/results/INV-063.md) | Exact affine gate substitutions and bounded symbolic measurement tracking; official evaluation pending |

| INV-064 | [Certified physical lifetime packing](wiki/results/INV-064.md) | Exact zero reuse and duplicate quotient with conditional scopes; Full PASS; no width improvement |

| INV-065 | [Structured branch-local scope analysis](wiki/results/INV-065.md) | Exact mux join with two complexity caps; Full PASS; no gate improvement |

| INV-066 | [Exact phase feature refit](wiki/results/INV-066.md) | Full-domain phase extraction, integer margin and rotation snap experiments; Full PASS; unchanged circuit |

| INV-067 | [Exact affine pair collapse](wiki/results/INV-067.md) | Local ANF proof on arbitrary states; Full PASS; unchanged circuit |

| INV-068 | [Clean carry gadget fusion](wiki/results/INV-068.md) | Source-motivated local phase proof; fusion and packing; Full PASS; fewer operations, no charged-cost improvement |

| INV-069 | [Predicate-restricted affine and quadratic phase](wiki/results/INV-069.md) | Exact proof after projected search; Full PASS; unchanged circuit |

| INV-070 | [Affine idle-interval lending](wiki/results/INV-070.md) | Exact endpoint relations and peak-pressure schedule; Full PASS; no width improvement |

| INV-071 | [Fredkin algebra and peak rank diagnostic](wiki/results/INV-071.md) | All-basis and exact promise-domain rewrites; sampled rank lower bounds; evaluation pending |

| INV-072 | [Common-factor fusion](wiki/results/INV-072.md) | Both full official PASS; unchanged circuit |

| INV-073 | [Rank-one quadratic ANF resynthesis](wiki/results/INV-073.md) | Exact affine conjugation to one Toffoli; both full PASS unchanged |

| INV-074 | [Cubic phase resynthesis](wiki/results/INV-074.md) | Exact sign polynomial decomposition; both full PASS unchanged |

| INV-075 | [Nonlinear endpoint lending](wiki/results/INV-075.md) | Both full PASS unchanged; no certified interval |

| INV-076 | [Weighted carry normalization](wiki/results/INV-076.md) | Macro PASS; 17.52% fewer weighted literals; active applicability unknown |

| INV-077 | [Active source profiling](wiki/results/INV-077.md) | Source hash reproduction PASS; active postprocessing profiled |

| INV-078 | [Signed parity coefficient residues](wiki/results/INV-078.md) | Macro PASS; 21.89% fewer low-weight literals vs canonical |

| INV-079 | [Intermediate source circuit screening](wiki/results/INV-079.md) | Both lanes full PASS; worse than final v155 |

| INV-080 | [Actual source carry normalization](wiki/results/INV-080.md) | Full PASS unchanged; zero runtime carry calls |

| INV-081 | [Dependency-preserving lifetime scheduling](wiki/results/INV-081.md) | Both full PASS unchanged; peak-cut reduction only |

| INV-082 | [Distant reachable-function cancellation](wiki/results/INV-082.md) | Exact cross-nonlinear CCX and phase function equality; full evaluation pending |

| INV-083 | [Rational phase-rank bounds](wiki/results/INV-083.md) | Exact unwrapped displacement certificates and expanded snap search; evaluation pending |

| INV-084 | [Distant Toffoli pairs with affine residual](wiki/results/INV-084.md) | Exact reachable bitplane identities; parallel full verification pending |

| INV-085 | [Symbolic multi-product affine quotient](wiki/results/INV-085.md) | Exact common-predicate multi-gate cancellation; parallel evaluation pending |

## Reference and validation

- [Benchmark comparison](wiki/BENCHMARKS.md)
- [Native Kickmix validation](wiki/validation/native-kickmix.md)
- [Original verifier](wiki/validation/official-verifier.md)
- [Normalized arithmetic CI](wiki/validation/normalized-arithmetic.md)
- [Open research priorities](wiki/ROADMAP.md)
- [Recording conventions](wiki/CONTRIBUTING.md)
- [Historical sources](RESEARCH_LOG.md)
