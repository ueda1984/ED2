# Official scientific-application evidence: independent readback (2026-12-08)

## Scope

The actual executed checkout is official PR #10 integration commit
`055e4177ca88393e02d15d16a362016fae16110b`. PR #11
`1a26d85dca64c4a3897c34f03b2453a2ff44469c` changed six documentation
files only. Do not relabel the native execution as PR #11 or a final release.

Downloaded the original three native CI artifact ZIPs and checked
the server-reported SHA-256 values, ZIP CRCs, case inventory, native
provenance, and input/output hashes. Downloaded the checked GNU
source-distribution artifact and independently rehashed all 430 files.
The ten Fortran source hashes, application runner, two documented
fixtures and document hashes agree with all three native receipts.

| Backend | Official push run / job | Artifact ID | Artifact ZIP SHA-256 |
| --- | --- | --- | --- |
| GNU 13 | [48001644685 / 147257939633](https://github.com/QS-Cube/ED2/actions/runs/48001644685/job/147257939633) | 16142070549 | 3768da1371f2f6b0d84d8b2ffa42aca719f5ad1a1249c44ba5b9f45ebf2e607e |
| GNU 14 | [48001644685 / 147257940009](https://github.com/QS-Cube/ED2/actions/runs/48001644685/job/147257940009) | 16141154219 | 9024c19f23fff1aae74d5c112182621b50b9d2b71bfb80741963e89f774855d8 |
| ifx | [48001644702 / 147257940358](https://github.com/QS-Cube/ED2/actions/runs/48001644702/job/147257940358) | 16141063328 | 85512d4ec4d3108d1f360350b72fc9e48aef562c13ee83438f83a619f02e0651 |

Checked source ZIP [16140928156](https://github.com/QS-Cube/ED2/actions/runs/48001644763/artifacts/16140928156):
`ed71fc0ef4f4db4e9df67420dbae56914c1191252a80f836464a713846f6982a`;
embedded tarball `d8c09c536b3eaf87eeb655e2bf320dd86a5a74195809fcfa0ba446dd3c050137`.

## New independent operator calculation

Constructed local spin matrices via tensor products, assembled the full
isotropic exchange and site fields in a sparse product basis, selected
the actual retained occupation window and local caps from each archived
input deck, and formed the trivial symmetry sector by diagonalizing an
explicit group-average projector. This is independent of the native
representative convention and the original application runner's operator
construction. Dense reference eigensolves used Python 3.13.5, NumPy
2.3.5 and SciPy 1.17.0; native compiler identities remain those recorded
in the artifacts. 74 distinct raw deck sets cover 77 cases per backend.

All 231 native cases passed: 123 plateau and 108 response cases.
Checked all 4,308 eigenvalue rows and 1,296 local spin components, plus
1,980 case input/output file digests.

| Backend | Cases | Largest absolute spectrum difference (J) | Largest local spin expectation difference |
| --- | ---: | ---: | ---: |
| GNU 13 | 77 | 2.042810365310288e-14 | 1.7486012637846216e-15 |
| GNU 14 | 77 | 2.042810365310288e-14 | 1.7486012637846216e-15 |
| ifx | 77 | 1.865174681370263e-14 | 1.6375789613221059e-15 |

GNU 13 and 14 output arrays agree exactly for these cases. The largest
GNU/ifx differences are 1.8207657603852567e-14 J for spectra and
9.159339953157541e-16 for local spin expectations. Recomputed all nine
finite-chain upper crossing fields from all competing sectors and the
five retained-window staggered susceptibility extrapolations for each
backend. The maximum deviation from the recorded exact susceptibility
is 3.100444345705e-10 for the magnetization derivative and
1.2711106833762642e-8 for the energy curvature. The four-site response
fixture is a cycle of coordination two, not a coordination-four square
lattice or the manuscript's larger grid.

## Floating-point flag diagnostic

All 77 logs per GNU backend report IEEE_INVALID_FLAG and
IEEE_DIVIDE_BY_ZERO; 68 per backend also report IEEE_UNDERFLOW_FLAG and
IEEE_DENORMAL. No ifx log has the GNU-formatted note; this does not
demonstrate that ifx sets no flags. An isolated local GNU 14.2/system
LP64 LAPACK diagnostic (without ED2) started with cleared flags and
observed invalid and divide-by-zero after ILAENV(10), and again after
a successful finite 2x2 ZHEEVR eigensolve (INFO=0, both eigenvalues
correct). This supports a plausible library-probe origin; it does not
localize the actual CI-linked library flags or explain all other
flags. No production code or IEEE policy was changed.

## Suggested concise supplementary wording

"The native implementation was checked against independently assembled
tensor-product spin operators for 77 small-system cases using each of
three compiler configurations (GNU Fortran 13 and 14 with LP64
LAPACK/OpenBLAS, and Intel ifx with sequential LP64 oneMKL). Across all
231 cases, the maximum absolute deviations of the complete selected
spectra and local spin expectations were 2.05e-14 J and 1.75e-15,
respectively. These checks validate the tested finite occupation
windows and symmetry sectors; the larger application data are validated
separately."

This is an offline readback of retained native spectra and observables,
not another native execution. Native final vectors and linked library
bytes are absent from the application artifacts, so no independently
reconstructed native residual is claimed. The manuscript's larger
mixed-spin and square-lattice data need their separate evidence. The
final release SHA and license decision are not qualified by this note.

## Retained reproducibility bundle

`ED2_official_application_audit_20261208.zip`
(SHA-256 `2724c5de52812631ae08936334d1164c05e812371750a458e022d8cb8307e977`)
contains the four original ZIPs, independent audit script, 231-case
JSON receipt, local LAPACK diagnostic source/log, README and SHA256SUMS.
It was generated and ZIP-CRC-checked in the review workspace, delivered
separately rather than adding binary artifacts to the software tree.
The latest Overleaf ZIP was not retrievable in this review, so the
manuscript itself has not been edited.
