# Official PR11 non-root installation and full ex9 reproduction — 8 December 2026

**Prequalification only.** This is a separate audit record; do not merge it into the production tree. No manuscript, numerical source, license, release date or tag was changed.

## Source and environment

- Official QS-Cube/ED2 commit `1a26d85dca64c4a3897c34f03b2453a2ff44469c`, tree `bef3e2d8ec9dba5f55378c1c5d475530792d4847`, rechecked as the current official main after the runs.
- Original CI source tarball from artifact 16143131822, SHA-256 `5fa0b6a1b29be8c41b8f49023a71b0a0fda75f407e59a1e6d1e9e8c873407ad7`; all 410 declared source file hashes verified again after the runs. See the preceding installation preflight.
- Debian 13, GNU Fortran 14.2, `-O2 -fopenmp`, system LP64 BLAS and LAPACK. Build, installation into isolated HOME/.local, make check, and uninstall succeeded as UID 65534 (nobody), not root. The enclosing sandbox administrator prepared the scratch directory and invoked runuser. Installed and built executables were byte identical. Executable SHA-256 `a166194556d45cb90bfa19b7da1628d247f3e9bae26a9b40436bd768a67f15dc`, also identical to the preceding local build. This is a specific Linux environment, not a general portability certification.
- Two configured OpenMP workers and one configured BLAS worker. The original colex run used the unmodified full-example wrapper; the lex/CSR run reused all 13 identical generated input files in a separate directory with the same executable. No final vector was saved.

## Newly executed full example

Both native executions passed the shipped comparison tool (energy, all 1000 local magnetizations, nine site pairs in each correlation format). No postprocessing was applied to fresh outputs. The historical ladder comparison alone uses the pinned reference's documented projection, not a correction to ED2's fresh output.

| Quantity | Default colex/padded | Certified lex/direct spool CSR |
| --- | ---: | ---: |
| Reduced dimension | 23719 | 23719 |
| E/J | 736.7224213680662 | 736.7224213680657 |
| Native residual/J | 3.936136786981879e-7 | 4.795208854429974e-7 |
| Lanczos steps | 140 | 135 |
| Energy error vs historical reference/J | 6.821210263296962e-13 | 2.2737367544323206e-13 |
| Local spin max error | 4.067302050714261e-13 | 1.4893641875346475e-13 |
| Cartesian max error | 1.916817254009726e-10 | 1.916817254009726e-10 |
| Projected historical ladder max error | 7.546083267799542e-11 | 4.785021424230651e-11 |
| Raw historical ladder max error | 1.391497152584205e-5 | 1.3914971308402052e-5 |

Raw fresh-to-fresh differences (indices, shapes and finiteness also checked): energy 4.547473508864641e-13 J, local spin 2.5779378631796135e-13, Cartesian 1.3805309217844453e-11, ladder components 2.7610618435688905e-11. Both native logs report residuals below 1e-6 J; this is not a saved-vector residual reconstruction. The single runs used different Lanczos iteration counts and were not a controlled matched-seed performance benchmark. No speedup is inferred.

The original wrapper invocation's outer tool reported status 1, while the captured runuser exit code, GNU time exit status, success marker and uninstall check all indicated success (0). Both saved outputs were independently read back with the original verifier; both passed. The outer discrepancy is retained as an execution-context anomaly, not concealed or attributed to a particular cause.

## Independent input/group audit

The actual input deck specifies 1000 spin-half sites, cap one, zero field, 3000 distinct isotropic unit-coupling bonds and coordination six. All six generator permutations preserve the bond set and have exact declared orders (10,10,10,2,2,2). The ordered words give 8000 distinct permutations, and 48000 generator-closure checks pass. For a permutation g with F_k fixed sites of g^k, the count of invariant triples is C(F_1,3)+F_1(F_2-F_1)/2+(F_3-F_1)/3. The sum over the group is 189752000. Burnside counting gives 23719 representatives from 166167000 raw triples. This independently confirms the actual selected basis dimension; it does not independently calculate the large eigenpair.

## Reproduction bundle

`ED2_OFFICIAL_PR11_NONROOT_EX9_20261208.zip`, 96 entries, 1405900 bytes, SHA-256 `b500ea4f009a4e1f510933a5e67f4a058cd2584641247a5dbcec99e4be5234d0`. Contains original source tar, source manifest and Git identity list, executed scripts, build and install/uninstall logs, binary receipts and bytes, generated input decks, both fresh output tables, original historical references, independent group-count script, comparison and readback receipts, and checksums. ZIP CRC and member hashes verified. The binary is evidence only, not a published distribution.

## Still pending

The final frozen release candidate, authorized license scope, actual publication date, all eight manual-dispatch CI workflows on the exact final SHA and their archive/ex9 receipts, and public release remain distinct gates. MIT stays effective. The local native runs are not GitHub Actions receipts. Read the Docs still requires a separate verification of the current official main deployment. No final qualification or release is asserted.
