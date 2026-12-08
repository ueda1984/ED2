# CPC source/evidence crosswalk — 8 December 2026

**Purpose:** manuscript handoff, not a release qualification or a new benchmark.
This working note is deliberately outside the production documentation and
distribution. Preserve the latest Overleaf manuscript separately; do not
merge this review branch into the software main merely to synchronize it.

## Frozen official baseline

- Canonical repository: https://github.com/QS-Cube/ED2
- [Official PR #10 integration](https://github.com/QS-Cube/ED2/pull/10):
  `055e4177ca88393e02d15d16a362016fae16110b`.
- [Official PR #11 documentation follow-up](https://github.com/QS-Cube/ED2/pull/11):
  `1a26d85dca64c4a3897c34f03b2453a2ff44469c` (merged 2026-12-08 06:44:01 UTC).
- Comparison from PR #10 to PR #11: exactly six documentation files,
  no Fortran, build definitions, test programs, measurement data, license
  or citation metadata changes. Both official push workflows succeeded:
  [documentation QA](https://github.com/QS-Cube/ED2/actions/runs/48004652383)
  and [release-readiness](https://github.com/QS-Cube/ED2/actions/runs/48004652476).
  Path-filtered CI is not final-release qualification.
- MIT remains effective. No new release date, version tag, release archive
  publication, DOI, or Apache-2.0 grant is asserted.

All evidence links below point to immutable source at PR #11, except
explicit historical commits and run URLs. A moving branch or documentation
URL must not replace the recorded measurement identity.

## Measurement identity and permissible use

| Evidence | Actual measured / source identity | Supported use in the manuscript |
| --- | --- | --- |
| PRESTO 31552–31554 | V4 `d5c8518d8d5347332e16c0d135902507dab6423f`; V5 `340ec891296e605950e9da1b9aa37a66ddaac5c3`, both with shared disposable instrumentation and fixed projected Marshall-sign start | Historical paired algorithm comparison and within-sector OpenMP scaling. Not a benchmark of the final released executable. |
| PRESTO 31700 | `e50f13767778321644d02a63782eb6d5d1ab4ed5` | Earlier basis/CSR/Hx campaign through 32768 sites; solver NOT_RUN. |
| PRESTO 31702 | Eight production modules match `a5faa654d6a8d402059a6b237e8ddf87ddcee678`; separately pinned scaleup driver/controller | Interacting capacity and four completed conventional Lanczos solves. One campaign, not comparative timing or strong scaling. |
| PRESTO 31789 | `138162edcf22b88eb997201a97bd1e86f2555327` | Paired cache-coverage and full-cache methods at fixed source, sector and eight workers. |
| PRESTO 31838 | `138162edcf22b88eb997201a97bd1e86f2555327` | Fixed-count Hx/placement evidence within its eligible scope; not automatically steady-state throughput. |
| PRESTO 31851 | `138162edcf22b88eb997201a97bd1e86f2555327`; 10 compiled Fortran files, configure.ac and source/Makefile.am previously matched fork `81abfb134027785d9e255c91f18309b36cb65252` | Same-node, same-workload process-to-answer paired ratios among three ED2 configurations; random starts and differing iteration counts. |
| PRESTO 31877 | `954e3e20cdf36a0737915d773a043842bf4d7e70` | Full ex9 physical reproducibility, both correlation formats. A single scientific run, not controlled speed comparison. |
| Official PR #10 full-ex9 CI | `3b795d32fa9ed596d38b5ffcaef1b63efa6e0c31`, identical tree to `055e4177ca88393e02d15d16a362016fae16110b` | Independent official integration-checkout full ex9, not a new PRESTO timing or final-release-SHA run. |

## New source-difference review

The GitHub comparison endpoints for the exact historical source commits
138162edc, 954e3e20, a5faa654d and e50f1376 against official PR #11
reported each historical commit as the merge base, zero commits behind,
and respectively 47, 36, 54 and 83 commits ahead. Thus these histories
are preserved in official main. The compared changed-file lists contain
respectively 63, 29, 86 and 129 paths, below the 300-file compare limit.
The table reports the difference of production Fortran paths in the
two Git trees, not a whole source-archive byte-equivalence assertion.

| Historical Git tree | Changed production Fortran files relative to PR #11 | Scope |
| --- | --- | --- |
| 138162edc (31789, 31838, 31851) | state_lists.f90 | 9 of 10 production Fortran files unchanged; configure.ac and source/Makefile.am unchanged |
| 954e3e20 (31877) | state_lists.f90 | 9 of 10 production Fortran files unchanged; configure.ac and source/Makefile.am unchanged |
| a5faa654d (31702 reference) | input_param.f90, get_expectation_values.f90, state_lists.f90 | The eight compiled production modules in 31702 exclude get_expectation_values.f90 and main.f90. Of those eight, input_param and state_lists differ. |
| e50f1376 (31700 reference) | input_param.f90, get_expectation_values.f90, state_lists.f90 | Same changed path set; keep the historical harness identity separately. |

For `state_lists.f90`, the historical blob is
`9c1cf2138c707118874813a09e67682363ebc754` (138162edc);
the official blob is `ced5f52f046bcdb685992c2f9d0d01e8bcb41ce7`.
Line-by-line review: the 31 added and six removed lines introduce
`counting_table_bytes`, check extents and int64 size products, check
memory budgets before the cumulative/initial exact and temporary
counting-table allocations, add STAT handling and explicit allocation
checks. The counting recurrence and subsequent Hx/solver algorithms
are not changed by this diff. This is a safety improvement, but it can
affect basis preparation time, memory-limit rejection and executable
identity. Do not present old timing ratios as newly measured on PR #11.

For the a5faa654d comparison, the changes in
`get_expectation_values.f90` (five format statements) and
`input_param.f90` (two format statements) explicitly include
three-digit scientific-notation exponents (ES24.15E3 or equivalent).
The reviewed lines affect output formatting, not operator coefficients.
Do not claim binary or output-file identity across those changes.

The comparison does not identify a new numerical discrepancy requiring
a large-scale PRESTO rerun. It also does not prove identical timings,
identical compiled binaries, or final release correctness. Existing
official native CI provides separate integration evidence. Preserve
the requirement for fresh complete ex9 and all eight workflows on the
actual final release SHA. If the paper is to claim measurements of that
exact release executable, rerun the specifically affected benchmark(s)
or retain historical-source wording.

### Independently repeat the source comparison

From a full clone of QS-Cube/ED2 with the required history:

```bash
set -eu
current=1a26d85dca64c4a3897c34f03b2453a2ff44469c
git cat-file -e "$current^{commit}"
for base in \
  138162edcf22b88eb997201a97bd1e86f2555327 \
  954e3e20cdf36a0737915d773a043842bf4d7e70 \
  a5faa654d6a8d402059a6b237e8ddf87ddcee678 \
  e50f13767778321644d02a63782eb6d5d1ab4ed5
do
  git merge-base --is-ancestor "$base" "$current"
  printf '\n%s -> %s\n' "$base" "$current"
  git diff --name-status "$base" "$current" -- 'source/*.f90' configure.ac source/Makefile.am
done
git diff 138162edcf22b88eb997201a97bd1e86f2555327 "$current" -- source/state_lists.f90
git diff a5faa654d6a8d402059a6b237e8ddf87ddcee678 "$current" -- source/input_param.f90 source/get_expectation_values.f90
```

This is a reproduction recipe, not a claim that these shell commands were
run during this review; the new comparison was made through the GitHub
compare and file-content APIs.

## Recommended claim-to-figure mapping

1. **Algorithmic improvement:** job 31553, L=12, R momentum, three
   flips, 96 actual workers. Full O_h basis phase 2.368x and complete
   wall 1.515x (median paired ratios); group setup 2.813x. Translation
   wall only 1.009x. Job 31554 strong scaling is within each fixed
   sector; the best observed wall speedups are 30.92x (translation,
   96 workers), 18.45x (reflections, 64), 10.25x (O_h, 64).
   No universal speedup, no cross-sector strong-scaling ratio.
2. **Caching:** job 31789, D=23719, eight workers: median paired
   full-padded vs on-demand Hx ratio 1204.41x; core-time ratio 169.01x.
   Core time is not end-to-end process elapsed. The five full-cache
   methods have distinct construction, Hx and RSS tradeoffs.
3. **Process-to-answer:** job 31851, D=4299, 16 configured workers,
   same node and input. Six paired measured rounds: default colex/padded
   0.545511 s median, lex/padded 0.151842 s, lex/direct spool CSR
   0.155865 s. Median paired default/lex 3.5928x, default/lex-CSR
   3.4934x. Different Krylov work counts; not a basis-only speedup.
   Historical QuSpin and adapted XDiag routes are context, not a matched
   stock-library performance ranking.
4. **Large interacting capacity:** job 31702, L=52, N=140608,
   D=69131728, 1313483174 ordered CSR records; child peak RSS
   198.023 GiB. Native residual 1.28e-14 J on a shifted Hamiltonian.
   A small residual establishes an approximate eigenpair; use the
   separately documented model-specific lower bound rather than
   asserting an exact lowest energy. No large-case checkpoint or
   observables, no retained final vector. One campaign; no NUMA causal
   inference from the L=52 Hx timing change.
5. **Full application validation:** ex9 is the 1000-site nearest-neighbor
   model in the 23719-dimensional sector, not the 4299-dimensional
   Stage 14 XXZ block. Job 31877: E/J=736.7224213680655,
   all 1000 magnetizations and nine pairs in both correlation formats.
   Raw historical ladder discrepancy remains about 1.3915e-5; the
   explicitly pinned reference projection gives maximum 6.973e-11.
   Preserve both values and distinguish recorded residual from
   independent saved-vector verification.

### Source-backed documentation

Use these files at the pinned official source:
- [Basis evidence](https://github.com/QS-Cube/ED2/blob/1a26d85dca64c4a3897c34f03b2453a2ff44469c/docs/vp/basis-construction.md)
- [OpenMP scaling](https://github.com/QS-Cube/ED2/blob/1a26d85dca64c4a3897c34f03b2453a2ff44469c/docs/vp/openmp-scaling.md)
- [Cache coverage](https://github.com/QS-Cube/ED2/blob/1a26d85dca64c4a3897c34f03b2453a2ff44469c/docs/vp/wk_dim_scaling.md)
- [31851 and historical-library methodology](https://github.com/QS-Cube/ED2/blob/1a26d85dca64c4a3897c34f03b2453a2ff44469c/docs/vp/benchmark-methodology.md)
- [31700 capacity](https://github.com/QS-Cube/ED2/blob/1a26d85dca64c4a3897c34f03b2453a2ff44469c/docs/vp/lex-capacity-results.md)
- [31702 eigensolves](https://github.com/QS-Cube/ED2/blob/1a26d85dca64c4a3897c34f03b2453a2ff44469c/docs/vp/lex-scaleup-results.md)
- [Official qualification and PRESTO ex9](https://github.com/QS-Cube/ED2/blob/1a26d85dca64c4a3897c34f03b2453a2ff44469c/docs/reference/release-qualification.md)

## Proposed manuscript text (for author review)

"The general symmetry-adapted basis and Hamiltonian-cache routines used
in the recorded development benchmarks have been integrated into the
canonical QS-Cube/ED2 repository. Benchmarks are identified by their
actual frozen source revisions and runtime configurations. The subsequent
official integration also includes checked counting-table allocations and
output-format safeguards; the quoted timings were not remeasured on the
final release executable. Separate official CI and full-example
reproduction evidence establish the recorded integration baseline."

Do not promote this paragraph to the manuscript without checking the
surrounding text, figure captions and supplementary source identities.
The latest manuscript ZIP was identified in prior work but was not
available as a readable attachment during this review. No LaTeX files
were edited and no new calculations were run.

## Remaining gates

1. Rebuild Read the Docs at the PR #11 commit and verify its public API
   receipt and actual updated content. At the time of this review the
   latest observed successful build was #36475832 at PR #10.
2. Review the latest manuscript/Overleaf package against the above
   evidence map; maintain the distinction between scientific correctness,
   performance, capacity and release qualification.
3. Obtain authorized license-scope and actual publication-date decisions.
4. Freeze the actual release candidate (not this manuscript-review
   branch); execute all eight manual-dispatch workflows and preserve
   the exact candidate-bound archive, full ex9 and receipt audit.
5. Publish only after approval; verify the tag, release tarball,
   versioned documentation and archival identifier.

No new scientific or publication claims are qualified by this note.
