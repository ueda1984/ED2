# ED2 (QS³-ED2) — v1.0.0 release notes

**First versioned software release.** These notes accompany the reviewed
`v1.0.0` source, once its tag and GitHub Release are published. Before
publication, cite the exact Git commit instead of treating these notes
as proof of a release.

## Software and scope

ED2 is an OpenMP Fortran exact-diagonalization program for quantum-spin
lattice models, supporting site-dependent spins, anisotropic exchange,
Dzyaloshinskii–Moriya interactions, external fields, user-defined spatial
symmetries, Lanczos and dense Hermitian eigensolvers, and LP64 BLAS/LAPACK.
It provides example input generators, documented inputs/outputs, and
optional complex-CSR/partial-cache Hamiltonian actions.

## Qualification evidence

- Independent small-system spin-operator and dense-H comparisons, complex
  BLAS/LAPACK ABI tests and native runtime/invalid-input regressions.
- GNU Fortran 13/14 with LP64 BLAS/LAPACK; Intel oneAPI ifx 2026.2.0
  and 2026.2.1 with oneMKL (sequential LP64), in distinct source-pinned
  CI records.
- The extended little-group audit passed 444 expected native outcomes
  across GNU 13.3, GNU 14.2 and ifx 2026.2.1 at development-fork PR #83:
  360 dense solves, 72 iterative solves and 12 controlled empty-sector
  rejections. Maximum independently reconstructed raw-space residuals
  were 1.775e-14 (dense) and 1.516e-8 (iterative) in the tested fixture
  energy units. See the [source-pinned compiler and physics evidence](docs/reference/backend-validation.md#independent-little-group-qualification-8-december-2026).
  These small-system results do not establish a general solver residual
  guarantee or certify the eventual release SHA.
- Unpacked `make distcheck` and SHA-256 checks for all author-maintained
  release inputs and generated build files.
- A separate full 1000-site, three-magnon, specified-symmetry-sector
  `ex9` reproduction with one energy, 1000 magnetizations and nine
  two-body correlations in each output format. The Ubuntu/Debian full
  runs use the same algorithm, not independent numerical implementations.
  PRESTO job 31877 reproduced the full example at the unpublished fork
  commit `954e3e20cdf36a0737915d773a043842bf4d7e70` with GNU Fortran 8.5.0,
  16 configured OpenMP threads and one configured BLAS worker. The
  independent Burnside count gives 23,719 symmetry representatives;
  the complete local and both correlation tables passed their checks.
  This is evidence for that snapshot, not for the eventual release SHA.
- Source-pinned PRESTO configuration, basis, cache, H-action and capacity
  measurements with distinct timing scopes and explicit qualification
  limits; see the [benchmark methodology](docs/vp/benchmark-methodology.md).

- Official integration in [PR #10](https://github.com/QS-Cube/ED2/pull/10)
  succeeded under MIT; all 15 PR jobs and 14 post-merge jobs passed.
  The [official integration baseline](docs/reference/release-qualification.md#official-integration-baseline-8-december-2026)
  records the tested tree, source archive, full ex9 PR result and exact
  source identities. These are integration receipts, not the final
  release-SHA qualification.

See [compiler validation](docs/reference/backend-validation.md) and
[release qualification](docs/reference/release-qualification.md) for exact
source revisions, CI runs, solver residuals, benchmark limits and raw
vs historically projected ladder-correlation comparisons.

## License and source boundary

The ED2 project software in this candidate is licensed under
[Apache-2.0](LICENSE). The original [MIT notice](LICENSE-MIT) and
[distribution notices](NOTICE) are included; historical and third-party
material retains its applicable terms. See the
[license transition review](docs/reference/license-transition.md).
This change does not publish the candidate or alter earlier distributions.

The [candidate qualification procedure](docs/reference/release-candidate-plan.md)
distinguishes path-filtered development CI from the full set of checks on the
frozen publication candidate. A successful metadata-only change does not
automatically run the full native ex9 example. Retain the run receipts for
the final checkout before publishing the version tag.

## Important limitations

- An occupation restriction describes a true symmetry sector only when
  the chosen Hamiltonian preserves it; otherwise ED2 diagonalizes the
  projected operator `PHP`.
- Spatial symmetry labels must define a consistent one-dimensional
  representation of the generated symmetry group.
- Lanczos convergence is not automatically certified for all parameter
  choices. Unresolved near-breakdown cases may be rejected deliberately;
  record independent eigenvector residual checks for scientific results.
- The legacy 1000-site reference has a known ladder-correlation discrepancy.
  The opt-in comparison projection applies only to the four identified
  historical reference tables, not arbitrary correlators or models.
- No claim of MPI, GPU offload, ILP64 compatibility, comprehensive OS
  portability, or a completed CPC publication is made. Intel ifx full
  1000-site `ex9` was not independently rerun.

## Reproduction and release artifacts

Record the exact source commit, configuration, compiler flags, linked
libraries, hardware, inputs, logs, numerical tolerances and output files.
For a checked release source tree:

```bash
python3 -B tests/check_release_metadata.py --release-tag v1.0.0
autoreconf -vfi
./configure FC=gfortran FCFLAGS="-O2 -fopenmp"
make -j2
make check
make distcheck
make dist
python3 -B tests/release_archive_preflight.py \
  --archive qs3-ed2-1.0.0.tar.gz \
  --expected-commit "$(git rev-parse HEAD)" \
  --release-tag v1.0.0 \
  --json-out release-source-manifest.json
```

The versioned source archive and SHA-256 manifest must match the *final
tagged commit*. GitHub automatic source snapshots are not substitutes
for the separately tested Autotools source archive. See
[CITATION.cff](CITATION.cff) for the approved version and, once fixed, the
actual publication date; use a Zenodo
DOI or CPC article DOI **only after it is actually issued**.

## Historical program materials

The 2023 Japanese PDF manual and archived ex9 reference data are retained
as historical materials; see the current online installation/input
documentation for actual semantics and build commands.
