# Research wiki conventions

[← Central index](../RESULTS_INDEX.md)

For each new result, add a stable INV-NNN identifier, exact statement, scope, proof or source path, reproduction command, validation status and (if applicable) immutable CI run/receipt. Separate proven statements, computationally verified results, estimates, conjectures and failed approaches. Update this index alongside implementation. Retain source history and do not duplicate routine progress into issue comments.

- One result per Markdown page in results/; use the stable ID as filename. Split independent subresults when appropriate.
- Keep the central index as a short navigation table; detailed statements, derivations and scope belong on result pages. Link existing proof and code files instead of copying them.
- Store validation receipts in validation/ (one run or coherent validation campaign per page), with run links, version/hash, test scope and verdict; link them from result pages.
- Store independent failed approaches and conjectures on their own pages and label them accurately. Do not mix speculative gate costs with measured scores.
- Update the result page and index in the same commit when practical. Use relative links for branch-local material. Preserve source history; issue #1 is for discussion only.

## Mandatory official-verifier gate for optimization iterations

For each new optimization iteration producing or modifying a runnable invsqrt circuit, generate the KMX candidate and launch the original Google verifier in GitHub Actions, pinned to the audited QArena source and hash. Run full-domain single-shot and the complete 64-shot protocol with the original settings. Preserve candidate hash, verifier version, resource counts, verdict, exact score and run/artifact links. Compare with the last verified best; do not promote a candidate solely on a proxy metric. An iteration with only mathematical progress or a classical datapath is explicitly incomplete for the circuit benchmark; implement KMX before claiming a measured improvement. Do not rerun an unchanged candidate solely for documentation changes. If a run is pending, failed, or blocked, report that state rather than a score. No verifier modifications or test-specific shortcuts.

## Atomic optimization commits

Starting with INV-012, use exactly one atomic implementation commit per optimization iteration: include the generator/circuit changes, tests and workflow changes, result/proof page, and central index update in the same commit. Build the tree against the current branch head and update the branch without rewriting history or overwriting concurrent work. Use a commit subject beginning with the stable INV identifier. Trigger the original verifier from this commit when a runnable candidate is available. Record subsequent official-verifier receipts, exact scores, and validation status in a separate follow-up commit referencing the tested commit SHA and run ID. Documentation-only receipt commits must not rerun an unchanged candidate. Preserve prior commits and existing validation runs; do not squash published history.

## Dual benchmark comparison (from 2026-12-11)

For every subsequent invsqrt optimization report, compare its full official verifier score against (1) our best earlier full-protocol PASS score, not merely its parent candidate, and (2) the best publicly documented standalone invsqrt cost we have identified. Refresh public evidence when reporting progress, preserve its date and source, and distinguish independently reproduced results from externally reported measurements. Never label an unverified external reference an absolute world record; the combined Kaggle leaderboard is not a standalone invsqrt ranking. Report internal improvement as 100*(1-new/previous_best) percent, external cost ratio as new/external_best, and required reduction to tie as 100*(1-external_best/new) percent when new exceeds external_best. For pending or proxy-only candidates, mark comparisons provisional and retain the prior confirmed record. The original Walsh baseline is historical context, not the primary comparator. Keep the two current references in BENCHMARKS.md and update them with new evidence. This documentation policy does not trigger a verifier rerun.
