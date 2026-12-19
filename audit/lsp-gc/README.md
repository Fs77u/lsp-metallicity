# Parallel analysis `lsp-gc` (copied into this branch on 2026-12-19 for third-party checking)

This directory is a copy of the shared-folder project `lsp-gc/`, carried out in a separate session on 2026-12-19, which the version-4.x
manuscript cites as "the parallel analysis". It was not developed in this git repository. Its pre-registrations are the files
`PREREG*.md`; each `PREREG*_FREEZE.txt` records the SHA-256 of the corresponding `PREREG*.md` and the UTC time at which it was frozen,
before the computations of that round, as written by that session. These freeze records are not git commits: the git commit time of this
directory is later than all of them, so the timestamps rest on the session's own records, which a third party can check only through the
SHA-256 values. Rounds 18-19: the field ANN differences were computed (round 18) before the round-19 rule was written (post hoc); round 23
(β on ANN) was written after the ANN metallicity differences of LSP stars were known. Input data (`data/`, 5 MB) are not copied; the fetch
scripts in `code/` retrieve them from the Gaia archive and GALAH DR4 TAP services.
