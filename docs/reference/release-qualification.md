# Release qualification and large-example validation

ED2 development `main` and Read the Docs `latest` are moving targets. A
successful merge or documentation build does **not** constitute a tagged
software release. The approved first version is `v1.0.0`. Before citing
it as a published release, verify that the Git tag and GitHub Release
actually exist; otherwise cite the full commit used for each calculation.

The [candidate preparation procedure](release-candidate-plan.md) records
the exact candidate/upstream diff and separates checks that can run now
from final large-run and publication evidence. The
[native application suite](../vp/native-application-reproduction.md) and
[figure pipeline](../vp/reproducible-figures.md) are included in source
archives and have their own CI evidence.

## Final publication gates for `v1.0.0`

1. Review a candidate branch and ensure the source tree is clean. Record its
   SHA, compiler/flags, BLAS/LAPACK implementation, operating system, and
   `ED2_*` environment options.
2. Check GNU Fortran 13 and 14 CI, independent small-system physics checks,
   bounds-checked runtime tests, and `make distcheck`. Keep logs and artifacts.
3. Run a fresh, resource-controlled `ex9` calculation, **including both
   two-body correlation files**, or document that the expensive example is not
   yet independently reproduced. `make check` and the regular CI do not
   execute this complete 1000-site workload.
4. Review solver residuals and numerical limitations. Treat GNU 13/14
   results and any Intel oneAPI ifx/LP64 oneMKL run as **separate recorded
   configurations**, with compiler versions, link libraries, and audit
   artifacts. An Intel compiler build alone is not a validation of all
   scientific input families; a 1000-site ifx ex9 run is an independent
   optional benchmark.
5. The approved initial version is `v1.0.0`; `AC_INIT` already reads
   `1.0.0`. The unpublished candidate records `version: 1.0.0` without
   `date-released`. The former planned date (20 November 2026) did not
   establish publication. Agree on the **actual** publication date, add it
   to `CITATION.cff` and repeat every final validation on that new SHA.
   Review the [release notes](https://github.com/QS-Cube/ED2/blob/main/RELEASE_NOTES_v1.0.0.md), known limitations,
   source package, and author/citation metadata.
6. Freeze the **final** reviewed commit SHA. Run
   `python3 tests/check_release_metadata.py --release-tag v1.0.0`
   and `tests/release_archive_preflight.py --archive <tar.gz>
   --expected-commit <full-final-SHA> --release-tag v1.0.0`. Require the
   GNU 13/14 physics, Intel ifx/MKL, documentation, ex9 reference and
   unpacked source-distribution checks to succeed **at that final SHA**.
   Preserve the exact tested tarball and its SHA-256 manifest; release a
   byte-for-byte identical artifact rather than silently rebuilding it.
7. With the appropriate repository permissions, create and publish the
   reviewed tag/release. Confirm that the tag points to the tested commit.
   Build the versioned Read the Docs pages and archive the matching source and
   checksums. Add an actual archival DOI only after issuance; do not cite a
   placeholder Zenodo or journal DOI.

The default `python3 tests/check_release_metadata.py` accepts development
with both CFF fields absent, an unpublished version-only candidate, and
complete versioned metadata where `version` and `date-released` both match
the intended release. The `--release-tag v1.0.0` check additionally
requires valid date and exact tag version. It rejects a date without
version, mismatches, malformed dates, and missing dates on tag builds.
These checks never create a release or an archive DOI.

The archive preflight requires every tracked release input: numerical
Fortran modules, test scripts/drivers, example generators and inputs,
historical reference tables, documentation and build templates. It compares
those bytes with the frozen Git commit. Regenerated Autotools files are
listed and checked separately against the build tree, because they depend
on the toolchain. Missing, changed or unclassified archive files fail. These
checks complement a successful unpacked `make distcheck`; neither replaces
scientific tests. Run `python3 -B tests/test_release_guards.py` for the negative
cases covering omitted/tampered solver sources and metadata transitions.

## Official integration baseline (8 December 2026)

The reviewed development snapshot was integrated into the canonical repository
in [PR #10](https://github.com/QS-Cube/ED2/pull/10) by an ordinary
two-parent merge. This preserves the historical reference commits used in
native cross-build comparisons. The PR checkout and the subsequent official
integration commit are distinct commits with identical Git trees.

| Identity | Full Git ID |
| --- | --- |
| Reviewed development head | `2200336a5ad05ce46579514709fd895791c9023a` |
| Official PR test checkout | `3b795d32fa9ed596d38b5ffcaef1b63efa6e0c31` |
| Integrated official main | `055e4177ca88393e02d15d16a362016fae16110b` |
| Shared Git tree | `cce9a68afad0ecb8fa6abb85b1f66b14de9c6bf0` |

All eight PR workflows (15 jobs) and all seven post-merge push workflows
(14 jobs) succeeded. Independent receipt review matched the first checkout
SHA, artifact IDs and upload digests in every job. All 15 PR artifact ZIPs
and 14 push artifact ZIPs were retained and their server-reported SHA-256
values, file lengths and ZIP integrity checked. The original full-ex9 run
belongs to the PR checkout, not the integrated commit.

| Workflow | Official PR run | Official main push run |
| --- | --- | --- |
| GNU generic complex CSR | [47999072795](https://github.com/QS-Cube/ED2/actions/runs/47999072795) | [48001644685](https://github.com/QS-Cube/ED2/actions/runs/48001644685) |
| Direct CSR | [47999072734](https://github.com/QS-Cube/ED2/actions/runs/47999072734) | [48001644690](https://github.com/QS-Cube/ED2/actions/runs/48001644690) |
| Padded-cache release | [47999072640](https://github.com/QS-Cube/ED2/actions/runs/47999072640) | [48001644674](https://github.com/QS-Cube/ED2/actions/runs/48001644674) |
| Certified lex basis | [47999072823](https://github.com/QS-Cube/ED2/actions/runs/47999072823) | [48001644723](https://github.com/QS-Cube/ED2/actions/runs/48001644723) |
| Intel ifx/LP64 oneMKL | [47999072787](https://github.com/QS-Cube/ED2/actions/runs/47999072787) | [48001644702](https://github.com/QS-Cube/ED2/actions/runs/48001644702) |
| Documentation | [47999072730](https://github.com/QS-Cube/ED2/actions/runs/47999072730) | [48001644805](https://github.com/QS-Cube/ED2/actions/runs/48001644805) |
| Source archive | [47999072643](https://github.com/QS-Cube/ED2/actions/runs/47999072643) | [48001644763](https://github.com/QS-Cube/ED2/actions/runs/48001644763) |
| Full native ex9 | [47999072788](https://github.com/QS-Cube/ED2/actions/runs/47999072788) | Not triggered by push |

The PR ex9 artifact 16140109675 retains the complete numerical output,
including both correlation tables, build and executable receipts and
79 internal file hashes. The pinned comparison program reproduced its
recorded result when rerun on the retained outputs: specified-sector
energy 736.7224213680657, maximum energy discrepancy 2.274e-13,
local magnetization discrepancy 1.245e-12, Cartesian discrepancy
1.917e-10 and ladder discrepancy 4.523e-11 after the explicit historical
reference projection. The raw ladder discrepancy (about 1.3915e-5)
remains recorded. This readback does not independently solve the
eigenproblem or verify a retained final eigenvector.

The official push source archive (artifact 16140928156) and PR source
archive (artifact 16140750593) each contain 410 declared inputs and
20 generated files. The 430 regular files and executable modes agree
exactly; different member modification times give different tarball
SHA-256 values. The push tarball SHA-256 is
`d8c09c536b3eaf87eeb655e2bf320dd86a5a74195809fcfa0ba446dd3c050137`.
The distribution is not the GitHub automatic tag snapshot and is not
a published release archive. Retain the actual final tested tarball.

The maintainer observed successful Read the Docs build
[36475832](https://app.readthedocs.org/projects/ed2/builds/36475832/)
for the integrated commit, including a strict MkDocs build.
This establishes the build receipt, not an independent check of live
page delivery or a versioned documentation deployment.

The baseline was integrated under MIT with no publication date or
version tag. It is not the eventual release commit. Complete the
eight manual-dispatch final-candidate checks, archive and metadata
review, and publication approval separately. Historical PRESTO
measurements retain their own source identities; this integration
and receipt audit do not constitute new timing evidence.

## How to complete the 1000-site ex9 verification

The `script_cubic_sp_HB/run.sh` example uses a periodic \(10\times10\times10\)
spin-1/2 Heisenberg lattice, `NODmin=NODmax=3`, three translations and three
reflections, with 9 requested site pairs. The unreduced sector contains
166,167,000 spin configurations; the example's saved reference reports
23,719 representatives in the requested symmetry sector. The expensive
pair-correlation stage is **not** covered by lightweight CI.

Run it in a **fresh source checkout or clean scratch copy** on a compute node,
not on a directory containing valuable past output. Its current example
script clears `eigenvalues.dat` but observable files are opened for append,
so preexisting outputs can invalidate comparisons. From the source root:

```bash
export OMP_NUM_THREADS=4
export OMP_DYNAMIC=FALSE
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

git rev-parse HEAD
git status --short
sh tests/run_ex9_reproducibility.sh

# If you already have a completed full run, compare it independently:
python3 tests/verify_ex9.py \
  --actual examples/cubic_sp_HB \
  --legacy-ex9-symmetry-projection \
  --json-out ex9-comparison.json
```

The compute is CPU/memory intensive. The wrapper does not submit a job or
request scheduler resources. It refuses pre-existing outputs to prevent
append contamination, then preserves complete inputs, output files, checksums,
and a run log under a new `ex9-audit-*` directory. It records the configured
compiler/flags/libraries from the generated Makefile, `config.log` when
available, executable hashes and dynamic linkage. A different compiler on
the shell's default PATH does not identify the compiler that built ED2.
Select the node class,
thread count, and job walltime under the local scheduler's policy; retain scheduler peak RSS,
walltime, stdout/stderr, complete input files, and the resulting
`eigenvalues.dat`, `local_mag.dat`, `two_body_cf_xyz.dat`, and
`two_body_cf_z+-.dat`. A killed, partial, or appended observable file is
**not** a successful result.

The comparison verifies all of the following:

- exactly 1 finite energy, 1000 complete local-magnetization rows, and 9
  rows of each two-body correlation format;
- ordered site/pair identifiers, spin-1/2 operator bounds, vanishing
  transverse one-site magnetizations, and total
  \(\sum_i\langle S_i^z\rangle=1000/2-3=497\);
- agreement between the Cartesian and ladder correlator output formats;
- absolute differences from archived reference values (energy tolerance
  `1e-7`, observable tolerance `1e-8`). The legacy ladder +-/-+ entries
  require the explicitly enabled real/even-reflection projection, while
  both the raw and symmetry-projected differences remain reported.

Use `python3 tests/verify_ex9.py` without `--actual` to check **only the
archived reference fixture**. That fast check is suitable for CI, but it
must **not** be described as a new 1000-site calculation or as independent
reproduction of the archived correlation functions. Even a full comparison
to archived outputs needs solver convergence and model validation to support
scientific claims.

If the full calculation is too slow, record the timed-out stage separately.
Optimize or parallelize the pair-correlation measurement only with
corresponding small-system independent-operator tests; do not change the
scientific benchmark or skip `cal_cf=1` merely to obtain a green check.

## Completed two-environment ex9 audit (19 November 2026)

Full ex9 calculations were completed with unchanged numerical source from
official main commit `63f81c198df6adfa992932e1b7c7fa5c359c8c43`.
The GitHub Actions audit checkout `035d81fa225e2cf362199f3e4b8d1a10a3da4ef2`
differs from main **only** by the audit workflow. Both executions used
GNU Fortran 14, `-O2 -fopenmp`, two OpenMP threads, one BLAS thread and
the supplied 1000-site/three-magnon input:

- Ubuntu 24.04, LP64 OpenBLAS/LAPACK:
  [full ex9 evidence run #44514651378](https://github.com/ueda1984/ED2/actions/runs/44514651378),
  6:50.75 wall-clock elapsed, 140 Lanczos steps;
- Debian/GNU Fortran 14.2, system LP64 BLAS/LAPACK:
  9:45.04 wall-clock elapsed; independently rebuilt from the same archived
  source snapshot.

The Ubuntu build job explicitly used `FC=gfortran-14` and linked
`-llapack -lopenblas`. Its older `environment.txt` collector printed the
default `gfortran` (13.3), which was not the selected build compiler. Use
the actual compile/link log for that audit. Generated build files in the
separately exported source snapshot are historical checkout files; the
Debian reproduction regenerated and reconfigured them before building.

The first run produced all four numerical output files but its historical
**raw** ladder comparison failed. This is a genuine archived-fixture
inconsistency, **not** an incomplete ex9 calculation. The previous
`calcu_cf` averaged only translation generators 1--3, omitting reflection
generators 4--6. The historical `two_body_cf_z+-.dat` consequently violates
the operator-adjoint identity
`<S^-_i S^+_j> = conj(<S^+_i S^-_j>)`
by as much as `2.7829938541e-5`. For the real, zero-momentum and
even-reflection ex9 state, these values must moreover be equal and real.

The corrected implementation produces Hermitian, real, pair-exchange
symmetric ladder correlations. The historical two channels are projected
**for comparison only** to their common real arithmetic mean, with
imaginary parts set to zero; all historical archive files remain untouched.
The explicit CLI flag
`--legacy-ex9-symmetry-projection` enables this *ex9-specific* projection,
and always records the unsymmetrized raw discrepancy.

This average is justified for the archived collinear pairs `(1,2)` through
`(1,10)` of this particular isotropic, zero-field, zero-momentum,
even-reflection ex9 input. Reflection along that line exchanges the two
oriented ladder channels; the transverse reflections preserve the pair
displacement. It is not a general correction for arbitrary real or
reflection-symmetric models: independent small-cube checks exhibit
off-axis pairs for which the two-channel mean is wrong. Projection mode
therefore requires the exact four historical numerical reference tables
by SHA-256; ordinary strict comparisons remain available for other data.
The computed output is never symmetrized or modified by the verifier.

| Full output comparison | Maximum absolute discrepancy |
| --- | ---: |
| Ubuntu vs Debian: energy | `6.82e-13` |
| Ubuntu vs Debian: all 1000 local magnetizations | `2.07e-12` |
| Ubuntu vs Debian: Cartesian correlations (9 pairs) | `4.66e-12` |
| Ubuntu vs Debian: ladder correlations (9 pairs) | `9.32e-12` |
| Ubuntu vs raw historical ladder archive | `1.39150e-5` |
| Ubuntu vs **symmetry-projected** historical ladder | `1.89112e-11` |
| Debian vs symmetry-projected historical ladder | `9.59420e-12` |

The matched energy is `736.7224213680655` (sector-specific);
`sum_i <S^z_i>=497`. The new runs are independent builds/environments of
the same code, **not** independent algorithms or independent verification
of every Hamiltonian term. They resolve the ex9 benchmark reproduction
question with the historical reference discrepancy explicitly documented.

The former `examples/ref_data/cubic_sp_HB` directory remains a historical
fixture. Do not overwrite or silently loosen comparisons to make it
appear to match. A future immutable release should separately archive
the newly computed outputs, build logs and source checksums.

## Completed PRESTO full ex9 audit (8 December 2026)

Job `31877.jpmjpr1911` reproduced the full example from the exact
unpublished fork-main commit
[`954e3e20cdf36a0737915d773a043842bf4d7e70`](https://github.com/ueda1984/ED2/commit/954e3e20cdf36a0737915d773a043842bf4d7e70).
The input remains the periodic 1000-site spin-1/2 Heisenberg cube with
three flips, three translations, three even coordinate reflections,
3000 nearest-neighbor bonds, one energy, all 1000 local magnetizations
and nine pairs in **both** correlation formats. This is the 23719
dimensional ex9 sector, not the 4299 dimensional Stage 14 XXZ sector.

The build used GNU Fortran 8.5.0, `-O2 -fopenmp` and the private
OpenBLAS linkage on PRESTO node02 (two 48-core Xeon Platinum 9242
sockets). The controller restricted its affinity to CPUs 0--15 and
configured 16 OpenMP threads, core places, close binding and one
BLAS worker; the native log reports max_threads=16. This does not
certify the actual team size of every kernel. The complete wrapper
took 4.26 s with GNU-time maximum RSS 21604 KiB; the native elapsed
line is 4.006 s. This single scientific reproduction is not a
controlled performance comparison with the earlier two-thread runs.

The first attempt (31873) stopped before native ex9 at a Python
3.6 subprocess keyword incompatibility in the legacy-projection
regression. The second used Python 3.6.8 and an external in-memory
translation of that one call to stdout/stderr PIPE and
universal_newlines=True. Assertions, fixtures, tolerances, the full
ex9 wrapper and all 425 files of the numerical distribution were
unchanged. The same keyword-equivalent edit is applied to the
regression test by this documentation update; it does not change
the native numerical source. Job 31877 completed with exit status
zero and the full readback PASS.

| Quantity | Result |
| --- | ---: |
| Raw dimension | 166167000 |
| Reduced dimension | 23719 |
| E/J (specified sector) | 736.7224213680655 |
| Rayleigh quotient / J | 736.7224213680653 |
| Logged native residual / J | 4.803057724275654e-7 |
| Lanczos steps | 135 |
| Sum of local Sz | 496.99999999988347 |
| Maximum energy difference from historical reference / J | 0 |
| Maximum local magnetization difference | 4.697353617189037e-13 |
| Maximum Cartesian difference | 1.916817254009726e-10 |
| Maximum raw historical ladder difference | 1.3914970944817022e-5 |
| Maximum ladder difference after pinned reference projection | 6.972973934371574e-11 |
| Maximum fresh ladder operator-adjoint gap | 2.1120486590847423e-21 |

The result archive was independently re-read with the pinned
execution kit: all 66 audited files, all 24 inner checksums, the
two executable digests, and all 425 source distribution members
(405 authored, 20 generated) match. The readback JSON regenerates
byte-for-byte. Both retained source archive and manifest match the
checked [GNU CI artifact](https://github.com/ueda1984/ED2/actions/runs/47943110442/artifacts/16116130628)
exactly. The ten production Fortran files, configure.ac, and
source/Makefile.am also match the earlier numerical snapshot
138162edcf22b88eb997201a97bd1e86f2555327.

An additional independent Burnside count sums 189752000 fixed
three-site subsets over 8000 coordinate-symmetry elements and
gives 23719 orbits. Transforming all nine complex operator
components at each pair with the Cartesian change of basis gives
a maximum complex discrepancy of 1.0842085953870396e-19; forbidden
nonzero-total-charge components vanish. This is an independent
count and observable-identity check, not an independent eigenpair
solve. The final native vector and linked library bytes were not
retained.

The complete raw archive and execution kit are retained separately,
not published with private scheduler environment logs. Their
SHA-256 identities are:

| Artifact | SHA-256 |
| --- | --- |
| ex9-full-31877.jpmjpr1911.tar.gz | `483cf8388e59125f48f77f68e04f11af9dff3d530701ea3bc62e6cde09cee6cd` |
| ED2_PRESTO_EX9_954E3E20_PY36FIX_20261208.zip | `8ec8c0313dcc95657637e0510f06fef9025134c21d1606be7ff948692370ed8d` |
| CI source archive | `5073fca79d9242d5d58ead18c20d42e4e7171ec1205b8f336405b86775fcf39d` |
| CI source manifest | `76e7ff45024470a2068d2bec707ed2206f66b64c8267711e5e60c9744f78a6cd` |

No historical table was overwritten; the raw ladder discrepancy
remains visible, and the ex9-specific projection is unchanged.
This result qualifies the recorded main snapshot, not a future
tagged release. The publication date, final SHA, final-SHA full
ex9, checked release archive and actual publication are separate
remaining gates.
