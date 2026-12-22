# Release publication and draft recovery

The [v0.5.0 release](https://github.com/long-algorithms/elliptic-descent/releases/tag/v0.5.0)
was published on 1 November 2026 at
[`882a0dac`](https://github.com/long-algorithms/elliptic-descent/commit/882a0dacc1a7fcbc3cf7ee337d033d2451604fbe).
Keep its tag and six assets together. A later build with the same version
can have different bytes, even when only the documentation changed.

## Publishing a new version

1. Choose an unused version. Align the package and runtime versions, gate
   constant, distribution checks and artifact name, workflow labels, release
   metadata, notes and version tests. Review the changes on a pull request.
2. Wait for all nine [required audits](v0.5.md#required-final-revision-gates)
   on the intended `main` commit. The gate checks the latest push run and
   attempt for each workflow path and name. Pull-request results cannot qualify.
   Pending or missing runs defer publication. A failed or cancelled run blocks it.
3. An authorized maintainer dispatches the release workflow manually on `main`.
   The checkout and publisher use the same dispatch SHA. If `main` advances,
   review the new commit and its audits before trying again. Pushes alone
   never trigger publication.
4. Confirm the final tag and release target resolve to that SHA. Verify the
   downloadable files against the asset digests and `SHA256SUMS`. Check the
   revision in the manifest, audit report and bundled `provenance.json`.
   A successful workflow that reports pending audits has published nothing.

The publisher checks each retained artifact against the digest from its
selected run, replays the inventory checks and rechecks the distributions
against the checkout. The verification bundle includes those original
artifact ZIPs, the source snapshot, audit report and run provenance.

## Interrupted publication

Inspect the authenticated release listing and the Git ref separately.
A published release is never a recovery candidate. If the tag points to
a different commit, stop. Do not delete the release or move the tag.

For an unpublished draft at the intended commit, verify its numeric ID,
tag and target before retrying. The publisher paginates the release and
asset listings. It retains identical files, replaces changed expected
draft assets by numeric ID and rejects unknown or duplicate names. A full
size and SHA-256 comparison must pass before and after publication.

For an older draft, the workflow grants no standing permission to retarget it.
A separately reviewed recovery using `--replace-draft ID@OLD_SHA` requires
the exact draft ID and prior SHA, no publication timestamp, no prerelease,
no existing tag and proof that the new commit descends from the old one.
A placeholder additionally requires `--recover-draft-tag EXACT_OLD_TAG`
and absence of both Git refs. Every metadata write includes both `tag_name`
and `target_commitish`. The new revision must pass all audits before any
draft mutation. Release 430578096 has already been published.

## Audit coverage

All nine workflows run on pull requests and on every push to `main`, including
documentation and tooling changes. Group construction and portable replay
run as dependent jobs with separate 20-minute budgets. Construction transfers
`.record` files. Only replay produces the final fixture and replay files that
the gate reads. All eight fixtures must pass both stages.
