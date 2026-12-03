# Separate Connect Cloud preview

Status (2026-12-03): the rebuilt viewer is deployed and browser-tested as a separate
[Connect Cloud preview](https://01a23c64-8e5f-c196-1c63-8d0e8456c795.share.connect.posit.cloud/).
Its [admin page](https://connect.posit.cloud/iandriver/content/01a23c64-8e5f-c196-1c63-8d0e8456c795)
is titled **BU3 single-cell viewer — preview**. Content ID:
`01a23c64-8e5f-c196-1c63-8d0e8456c795`.

Publish #1 used commit `d8ee471bd13cd25cb59fcd64fe7120568cd2df13`, branch
`codex/bu3-shiny-viewer`, primary file `viewer/app.R`, R 4.6.0 and all 31 exact
locked runtime package versions. Build duration was 8 seconds. The first worker
reported starting at 09:52:40 Eastern and listening at 09:52:41. These log timestamps
are not an end-to-end user latency measurement. Automatic republishing is off;
subsequent documentation commits do not change the tested deployment.

The owner downloaded the original bundle for dashboard app 150795. An owner-only
copy was preserved outside Git. All 88 manifest file checksums match; the saved
object also exactly matches the public source used by the rebuild. No archive or
private reference was uploaded. The approved GitHub integration has read access
for only the public `iandriver/ips17-BU3-single-cell` repository.

The original shinyapps.io app was not archived, redirected or redeployed. Connect
Cloud currently has no linked shinyapps.io account. Linking would grant access to
that account's applications and requires owner authorization through the normal
flow before migration eligibility can be checked. No migration has been staged or
finalized. The identity of any purge-flagged app remains unverified.

## Original preservation procedure

Sign in at <https://www.shinyapps.io/admin/> as the authorized owner. Identify the
application by its exact URL:
<https://iandriver.shinyapps.io/ips17-bu3_single_cell_data/>. Do not use the PDGFRA
app. In Application View → Bundle → Download, save the original bundle to a private
directory outside the repository. Record its hash and inspect the archive contents
locally, including the entry point, data and dependency manifest. Do not push the
bundle, tokens, private reference, dashboard logs or credentials to GitHub.

## Reproduce the separate viewer deployment

To create an equivalent separate deployment, after signing in at <https://connect.posit.cloud/>, create a separate Shiny for R
content item using this public repository, branch `codex/bu3-shiny-viewer`, and
primary file `viewer/app.R`. Keep the dedicated branch; turn automatic republishing
off while testing. Use the adjacent `viewer/renv.lock` and verify the runtime is
R 4.6.0. Do not choose an existing production content ID or the default branch.
No secrets are needed. If the GitHub integration needs new repository permissions,
the account owner should review and grant those permissions in the normal UI.

Verify the new content URL, deployment log, sleeping/cold startup, trajectory,
all metadata selectors, `nkx2-1` and `cd47` search, all six paper genes, unmatched
search, selection recovery and point inspection. Compare against the local tests
and Figure 6. Record the exact content ID, tested commit and observed URL before
adding a preview link to README. Do not label the preview a validated replacement
before those checks pass. Free-plan preview content may be public; it contains only
already-public repository data.

The [GitHub workflow](https://docs.posit.co/connect-cloud/user/publish/github.html)
selects a branch and primary file. The [R platform guide](https://docs.posit.co/connect-cloud/user/platform/r.html)
requires a lockfile or manifest and supports R 4.6.0. A manifest overrides renv.lock,
so this viewer includes only the lockfile.

## Linked migration, if eligible

In Connect Cloud Admin → shinyapps.io, inspect eligibility for the exact BU3 app.
Account linking grants application access and must be completed by the owner through
the legitimate flow. Stage Migrate and test the Preview before considering cutover.
The [migration guide](https://docs.posit.co/connect-cloud/user/shinyapps-migration.html)
says Finalize permanently redirects the old URL and archives the original; it cannot
be undone. Stop and obtain Ian's explicit approval before Finalize. Keep archived
content in place to preserve its redirect. A rebuilt standalone preview and a
migration preview have distinct content IDs; verify the intended target carefully.

The [Kotton Lab portal](https://www.bumc.bu.edu/kottonlab/bioinformatics-portal-kotton-lab/)
references the old URL. No lab contact or third-party page changes are authorized.

## Codex project

The checkout is `/Users/iandriver/Documents/ChatGPT/ips17-BU3-single-cell`. The
Codex project listing did not contain this path. Available project tools listed and
organized existing projects but exposed no registration control. Native app access
was blocked by the computer-use safety policy. The owner-only remaining step is
Codex → Add project → select that folder. Sidebar registration is not claimed.
