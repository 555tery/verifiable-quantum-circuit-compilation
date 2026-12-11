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
