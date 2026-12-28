# Install PichAnalysis on macOS

1. Open **Apple menu > About This Mac** to identify your processor. Download
   `PichAnalysis-0.3.0-macOS-arm64.dmg` for Apple Silicon or
   `PichAnalysis-0.3.0-macOS-x86_64.dmg` for Intel.
2. Verify the DMG against the published SHA-256 checksum. Open the disk image
   and drag **PichAnalysis.app** into **Applications**.
3. Eject the disk image and launch PichAnalysis from Applications. This build
   pipeline does not provide Developer ID signing or notarization, so macOS
   may display a security warning or block opening the application.

To upgrade, quit PichAnalysis and replace the app in Applications. Keep
projects, results, and database storage outside the app bundle. R and its
packages are installed separately. See [runtime dependencies](runtime-dependencies.md).
