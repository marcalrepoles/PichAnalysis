# Stable updates and full installers

The application checks the public GitHub Releases API for stable versions.
The canonical version is `src/pichanalysis/version.py`. Change it as part
of a release, then use the identical version in the tag (`vMAJOR.MINOR.PATCH`).
The package, title bar, installer build names and manifest derive from it.

## Prepare a release

1. Write release notes and build the complete Windows installer with the
   existing `packaging/windows/build_windows.ps1` procedure. Keep the existing
   Inno Setup AppId and per-user install location.
2. Build macOS with `bash packaging/macos/build_macos.sh arm64` and the
   equivalent Intel build on matching hardware. The manual
   **Prepare macOS distribution artifacts** workflow can produce both DMGs.
   It uploads build artifacts for maintainers only and has no release write
   permissions. The macOS bundle identifier remains `org.pichanalysis.app`.
3. Test fresh install, upgrade over the previous version, reinstall, and
   uninstall with disposable data. Confirm that R is available separately
   and follow the bundled runtime dependency guidance. Use known compatible
   R packages already installed on the target.
4. Put the completed installers in one directory and generate the manifest:
   `python packaging/make_update_manifest.py release_artifacts --tag vMAJOR.MINOR.PATCH --date YYYY-MM-DD --notes PATH`.
   The tool writes `pichanalysis-update.json` once and calculates size and
   SHA-256 from the files. Archive the previous manifest before generating
   a replacement. Review the tag, notes, release date and platform matrix.
5. When authorized, tag the tested revision and prepare a draft GitHub
   Release. Attach the installers and manifest together. Publish as stable
   after verifying every attachment name and digest. Check from the previous
   compatible app using **Check for updates**, then verify the installer
   download on each available platform.

Manifest schema 1 has `version`, `release_date`, `notes` and
`installers`. Each installer has `os`, `arch`, `name`, `url`,
`size` (bytes) and lowercase `sha256`. Windows supports `x86_64`;
macOS supports `x86_64`, `arm64` and optionally `universal`.
Only files attached to the same stable GitHub release are eligible.
GitHub HTTPS plus the published SHA-256 verifies transfer integrity.
This does not independently authenticate a release after a repository compromise.

## Install and preserve data

The Windows installer supports a fresh install, in-place upgrade and repair
with the same AppId. Its files and managed shortcuts are in the installer
scope; user data is outside it. The installer and updater protect against
replacement while PichAnalysis is running. Close active operations and keep
a project backup before upgrading. A Windows setup failure may require
reinstalling the previous complete package.

On macOS, quit the application, open the verified DMG, drag
`PichAnalysis.app` into Applications and choose Replace. The DMG also
supports installation on a clean Mac and same-version replacement. To keep
a rollback copy, first copy the old bundle to a separate backup location.
Keep projects and databases outside the application bundle. The first
distribution is not notarized. Gatekeeper may warn or block opening,
depending on OS and organization policy. Use only Apple's per-app approval
where available or consult the administrator. Never disable security globally.

The installer does not bundle R or scientific databases. Project data,
preferences, logs, custom scripts and historical run snapshots are independent
of replacing the executable and its bundled default scripts.
