# Official Apache-2.0 integration — 8 December 2026

Official [PR #12](https://github.com/QS-Cube/ED2/pull/12) was merged at 18:45:15 JST (09:45:15 UTC). Official main is `eab8d56958e04b3e0b04b2aace281ac744bc322d`, with tree `f59b9905fea0775b271efd02c8dfd95c315a64eb`, equal to both the approved branch head 38a15b19d30d6138b4766e774660fb76fb3abfe0 and the PR checkout bf553c3d194d8c9145f42b97d5f1031f2044c69a. The 12 changed paths are license, notices, metadata, documentation, distribution and validation changes; no numerical source or benchmark data changed.

The maintainer confirmed the policy and applicable authority/rights scope in the review. The official project software now uses Apache-2.0 as scoped in NOTICE. The original MIT text is preserved byte-identically, with Git blob a9daf81583335f6285e69fd8bf59bdefcc0855ea. Apache text blob ff9ad4530f5716304e042cbac72cecd7c40f0e0e; NOTICE blob 814112b6275983410cab6d36b8e5c10cb6882ef3; CFF blob aa25d3cb3b25906521603ed5fb8baa97a38f98dc. Historical and third-party terms are unchanged. The CFF version remains 1.0.0 and date-released is unset.

PR-triggered runs 48031864063, 48031863976, 48031863981 and 48031863948 completed successfully, all eight jobs. At the last observation post-merge runs 48032634253 (release readiness), 48032634163 (GNU), 48032633874 (docs) succeeded, and 48032634092 (ifx) remained in progress.

Independent offline readback reconstructed the entire old Git tree from the prior 503-path scope inventory and the merged 505-path tree from the 12-path delta, matching both tree IDs. It verified original API-reported ZIP digests, CRC, exact regular-member set, all 432 SHA-256 values, owner executable modes, and the actual Git blob IDs and modes of 412 declared inputs. This was performed for both PR and exact official post-merge artifacts:

| Source | Artifact ID | ZIP SHA-256 | Tar SHA-256 |
| --- | --- | --- | --- |
| PR | 16153704579 | 6487e3c137581eb188adbd3549696fb3e69e4ab61b17fe311c333a8f7e173182 | 9cf9c8836f8a572eebd1c6c56207285e8ed4285fa1bcf64f3f9b08b8aa3f4d02 |
| Official merge | 16155605638 | 883cb692c87e30eae4787c4b47a9f0402a8323f3c3d70d28046abcbc085564a9 | eb8b460e63e75320bd5650bd677ec8baabe6df8847743b4b3714c76091609bfe |

All four license/metadata blobs matched in both archives. The 20 generated inputs were checked against each archive manifest, separately from authored files. Both receipts are release_candidate, not dated final release metadata. The public Read the Docs homepage still displayed MIT at the observed fetch; its API build list was not accessible. Rebuild and verify the official source commit and actual public content.

No manuscript change, date, tag, release, DOI or final-candidate workflow dispatch was performed. The remaining gate is the actual publication-date decision and full eight-workflow qualification of the final immutable candidate; do not relabel this integration archive as a final release. The fork PR #90 is review only. The review branch is not intended for production merge.
