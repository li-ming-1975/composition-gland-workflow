# Release and archiving procedure

This repository is archived on Zenodo through the GitHub integration. Every GitHub **release** produces one
immutable Zenodo record and one version DOI; the concept DOI stays the same and always resolves to the newest
archived version.

Current identifiers

| Item | Value |
| --- | --- |
| Concept DOI (cite the workflow) | 10.5281/zenodo.25452929 |
| v1.0.0 version DOI | 10.5281/zenodo.25452930 |
| v1.0.1 version DOI | 10.5281/zenodo.25453192 |
| v1.1.0 version DOI | assigned when the release is archived (record follows the v1.1.0 release) |

## When to cut a release

Cut a release only when something a reader would re-run or re-check has changed:

- analysis code, marker lists, derived tables, supplementary workbooks;
- README or `CITATION.cff` content that a citation should carry (author list, license, title);
- `.zenodo.json` metadata.

Do not cut a release for typo fixes in comments, formatting-only commits, or local scratch work. Every release
creates a permanent public record.

## One-time setup (already done for this repository)

1. Zenodo account connected to GitHub (Zenodo: Settings -> Linked accounts -> GitHub).
2. ORCID connected (Zenodo: Settings -> Linked accounts -> ORCID), so the record carries the ORCID iD.
3. Repository toggle switched **ON** (Zenodo: Settings -> GitHub -> the repository row).
4. `.zenodo.json` present at the repository root; it overrides title, creators, license, keywords and description
   for every future release.

## Release checklist

1. Working tree clean and `main` up to date:

   ```powershell
   cd D:\new-chat\paradol\repo\composition-gland-workflow
   git status --short
   git pull --ff-only
   ```

2. Bump the version and date in `CITATION.cff` (`version:`, `date-released:`). Keep the concept DOI line as is.
3. Check `.zenodo.json` whenever the author list, affiliations or license changed.
4. Commit, tag, push:

   ```powershell
   git add -A
   git commit -m "Release v1.1.0"
   git push origin main
   git tag -a v1.1.0 -m "v1.1.0"
   git push origin v1.1.0
   ```

5. Publish the GitHub release (this is what triggers Zenodo):

   ```powershell
   gh release create v1.1.0 --title "v1.1.0" --notes-file release_notes_v110.md
   ```

   Release notes should list what changed and, if relevant, state explicitly that code and tables are unchanged.

6. Wait one to five minutes, then confirm the new version record:

   - Zenodo setting page shows the repository with a version DOI badge;
   - the concept record page (https://zenodo.org/records/25452929) lists the new version under "Versions".

   Quick check of webhook delivery:

   ```powershell
   gh api repos/li-ming-1975/composition-gland-workflow/hooks --jq '.[].id'
   gh api repos/li-ming-1975/composition-gland-workflow/hooks/<hook-id>/deliveries --jq '.[0:5] | .[] | {event, status_code, delivered_at, status}'
   ```

   A `202` means Zenodo accepted the event. `409` is duplicate delivery and `500` is a transient retry; both are
   normal as long as one delivery returned `202`.

7. Record the new version DOI in the manuscript's Data availability / Code availability statement, and keep using
   the concept DOI when citing the workflow as a whole.

## DOI usage

- Citing the workflow in general, or "the latest version": concept DOI `10.5281/zenodo.25452929`.
- Reproducing a specific set of numbers: the version DOI of the release that was analysed.
- Badge in README points at the concept DOI, so it never needs editing after a release.

## What Zenodo archives

Zenodo archives the repository snapshot at the tagged commit, as a single zip. Consequences:

- files outside the repository are not archived; put everything needed for reproduction inside the repo;
- anything committed after the tag is not in that release;
- the archived zip contains the repository as of the tag, so do not describe version-specific DOI values inside
  files that are themselves archived unless the value is final at tag time.

## Troubleshooting

| Symptom | Cause | Action |
| --- | --- | --- |
| `CRYPT_E_REVOCATION_OFFLINE` or `Recv failure: Connection was reset` on push | local network cannot reach GitHub reliably | retry the push two or three times; if it keeps failing, switch network or VPN. Do not disable certificate checks globally |
| Zenodo page still shows the old version after five minutes | processing queue | check webhook deliveries (step 6); if `202` was returned, wait longer and reload |
| New record missing the ORCID or license | `.zenodo.json` outdated or malformed | validate the JSON locally, fix, cut a new patch release |
| Release created but no Zenodo record at all | repository toggle off, or webhook disabled | Zenodo: Settings -> GitHub -> toggle ON, then publish a new release; existing releases are not retro-processed automatically |
