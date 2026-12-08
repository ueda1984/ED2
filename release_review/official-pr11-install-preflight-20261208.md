# Official PR11 source-distribution and installation prequalification — 8 December 2026

**Status: PASS for the recorded scope; NOT final release qualification.** This branch is an audit record only. Do not merge it merely to record the results. The manuscript was not edited.

## Immutable source and archive

- Official commit: `1a26d85dca64c4a3897c34f03b2453a2ff44469c`; tree `bef3e2d8ec9dba5f55378c1c5d475530792d4847`.
- Official [release-readiness run 48004652476](https://github.com/QS-Cube/ED2/actions/runs/48004652476), source artifact 16143131822. ZIP SHA-256 `dd3e7a708997112f545384240129fbc930b1b50b3f09b7656764cc98477ec373`; embedded tar SHA-256 `5fa0b6a1b29be8c41b8f49023a71b0a0fda75f407e59a1e6d1e9e8c873407ad7`.
- All 430 archive regular files rehashed (410 declared inputs, 20 generated inputs), exact path set and owner-executable modes verified. The official Git tree has 503 tracked regular files and is nontruncated. Selecting the declared inputs by the repository preflight rules gives the same SHA-256 as independently computed from the actual archived source bytes and modes: `887748a0bb544d0d712a79666ac12b4bcbf56695872b860e2a2ccfe3b7e6cf11`. Canonical representation is 410 sorted ASCII rows of path, TAB, Git mode, TAB, Git blob SHA-1, LF (35060 bytes). Generated Autotools files are checked separately against their manifest. All declared source hashes remained unchanged after the local build/tests.
- Official [documentation run 48004652383](https://github.com/QS-Cube/ED2/actions/runs/48004652383), artifact IDs 16143540305 (static), 16142599174 (browser), 16142459423 (figures). All original ZIP hashes and CRCs checked; static/browser receipts PASS (55 pages, 5631 internal reference checks, 32 legacy anchors, 1124 math containers), all 28 checksummed figure files match. Browser receipt is for local pinned MathJax, not live CDN verification.

## Fresh installation test

Rebuilt directly from the exact archived tar (no Git checkout required). Debian 13, GNU Fortran 14.2.0 (Debian 14.2.0-19), `-O2 -fopenmp`, system LP64 `-llapack -lblas`. Configure, make -j2, make check, make install into an isolated prefix, byte comparison of build/installed executables, and make uninstall all succeeded. The installed binary SHA-256 was `a166194556d45cb90bfa19b7da1628d247f3e9bae26a9b40436bd768a67f15dc`. This was a root sandbox using an isolated prefix, not an actual non-root UID test or a system installation. The initial capture_build invocation for the installed path was rejected as designed; the accepted build-directory receipt binds the byte-identical executable. No linked library bytes are claimed to have been hashed.

## Fresh native validation with the installed executable

| Suite | Outcomes | Maximum observed errors |
| --- | --- | --- |
| Scientific applications | 77/77 PASS | Spectrum 1.599e-14 J, local spin 1.444e-15 |
| Independent spin-matrix regression, 1 requested thread | 49/49 PASS | Energy 1.555e-14; magnetization 1.536e-12; Cartesian correlation 1.496e-12; ladder correlation 2.293e-12 |
| Same regression, 4 requested threads | 49/49 PASS | Energy 9.326e-15; magnetization 1.112e-12; Cartesian correlation 1.013e-12; ladder correlation 1.274e-12 |
| Little-group audit | 120 dense solves, 24 iterative solves, 4 expected empty-sector rejections, all expected outcomes | Dense maximum reconstructed full-space residual 1.400e-14; iterative 8.598e-9 |

Total: 323 native attempts including four controlled empty-sector rejections, zero unexpected failures (excluding make check). These are existing small regression fixtures, not new physics or performance results. Thread settings are requested configurations. The independent saved-vector residual is the little-group result, not a result for the 77 application cases.

## Retained package

`ED2_OFFICIAL_PR11_INSTALL_PREFLIGHT_20261208.zip`, 4575136 bytes, SHA-256 `3e8a94b10179b74f993f74a9650e7ad5847889dc888e35de4ff5e10ba1c9fc42`. Contains original CI ZIPs, source Git identity list, receipts, full case data, logs, binary for evidence only, read-only archive checker, reproduction instructions and checksums. Offline checker was executed successfully. Reproduction shell recipe was assembled from the executed commands, not separately run as one script. No new release binary or tag.

## Remaining gates

The latest observed public Read the Docs build #36475832 was still at `055e4177ca88393e02d15d16a362016fae16110b`. Rebuild official main and verify the public receipt. PR11 docs and source archive CI have passed, but the other exact-final-SHA manual-dispatch workflows and fresh full ex9 have not been run here. Final publication date and authorized license decision remain pending; MIT is effective. No archive DOI, tag or release has been published by this review. Perform all eight workflows and inspect the final candidate-bound artifacts after approval and freeze. No final release qualification is asserted.
