# v1.0.0 final candidate verification — 8 December 2026

Official main and frozen branch qualification/v1.0.0-20261208 both at `1514a1e9917943b5790d9f7fb938dbc11e7c3c80`, tree `4591f2da6feee5c4d17d8d1411dfa2f28cf64051`. CFF version 1.0.0, Apache-2.0, intended date 2026-12-08 JST. Actual release/tag not yet present at observation. All eight exact-SHA first-attempt manual dispatches and 15 jobs succeeded.

| Workflow | Run ID | Artifacts |
| --- | ---: | --- |
| main-generic-csr.yml | 48042109707 | 16158859102, 16158388755 |
| main-csr-direct.yml | 48042154666 | 16158907149, 16159920742 |
| main-csr-release.yml | 48042194844 | 16157514469, 16157459528 |
| certified-lex-basis.yml | 48042246477 | 16160390377, 16158487897 |
| intel-oneapi-ifx-mkl.yml | 48042284629 | 16159346934 |
| ed2-docs-qa.yml | 48042330180 | 16158164038, 16159925648, 16158683229 |
| release-readiness.yml | 48042365214 | 16159531040, 16158919497 |
| ex9-reproduction.yml | 48042398131 | 16159527583 |

The full REST responses were checked live for exact repository/workflow/ref/SHA/event/attempt, counts, job status and steps, artifact run association, expiry and digests. All 15 actual decoded job logs were checked for the first checkout SHA, exactly one upload digest and matching artifact finalization ID. All 15 original ZIPs downloaded and checked against API sizes/digests and ZIP member paths/CRCs (23,279 regular members). The full unmodified REST responses and logs were not retained as files in this audit; the existing gh-based offline collector was not invoked (gh unavailable). Preserve those separately before expiry if using that collector. This report is a condensed live audit and independently replayable byte-level verification, not a fabricated original collector receipt.

Reconstructed the 505-path Git tree from the prior reviewed inventory and actual 12-path changes, checked 412 declared source inputs against Git blob IDs and modes. Shipped verify_distribution and verify_ex9 passed. The exact final tarball from artifact 16159531040 is qs3-ed2-1.0.0.tar.gz (1,090,636 bytes), SHA-256 `30693b88970b2d466b208636afa7a6781d23b15ffe20c9c558dba1c4fe04438c`; 412 declared inputs + 20 generated files. Outer ZIP SHA-256 `6e4c89a4e06298b736b9a9f3a0cc35fd692522ba2de99269f9e2d4c4e4428e4b`. Explicit prospective v1.0.0 metadata check passed. License, MIT notice and NOTICE are retained as committed.

Full ex9 artifact 16159527583 has 79 hash-listed members, 19 candidate source snapshots and both binaries verified. Re-reading the four fresh output files with the shipped verifier reproduced numerical receipt exactly except local paths. E/J = 736.7224213680661; max errors vs archive: energy 5.684341886080801e-13 J, local magnetization 1.8746115770795768e-13, Cartesian 1.916817254009726e-10, pinned legacy-projected ladder 3.039869202713097e-11 (raw historical discrepancy 1.3914969588358023e-5). Total Sz 497.0000000005407. Native in-memory residual 9.115155864897653e-7 J, recorded diagnostic, not independently reconstructed. Full wrapper returncode 0. No independent new native computation or performance qualification in this audit. Scientific application summaries 77/77 on each backend, 231 total; point-group summaries 444 expected outcomes, including 12 controlled empty-sector rejections. Read 79 top-level audit/summary JSONs; all reported status/pass counts passed; 28 figure manifest entries checked. No claim of exhaustive semantic validation of every nested record.

Evidence ZIP ED2_V1_0_0_FINAL_CANDIDATE_EVIDENCE_20261208.zip, 58,520,128 bytes, SHA-256 `e893abbe175aeee479c66511ed143bb4d9f8ab8b6fbe6db4e8ee7565e3e4b4e1`; 28 members, original 15 CI ZIPs, reproducible byte-level checker, inventories, condensed receipts, exact tar, original manifest, release text and checksums. CRC and member checksums verified. Do not distribute the evidence ZIP as software; publish only exact tar and release checksum/manifest. 

Public RTD latest remained at build 36475832, commit 055e4177ca88393e02d15d16a362016fae16110b, and MIT text. Local docs qualification is not a live deployment check. Rebuild latest and activate/build the actual versioned tag after authorized publication. No tag or Release yet; no DOI or manuscript changes. Publish only with actual local date equal to CFF date, exact frozen SHA and checked assets; if date slips, revise metadata and requalify. This audit-only branch must not be merged into production.
