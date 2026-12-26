#!/usr/bin/env bash
set -euo pipefail

architecture="${1:-}"
if [[ "$architecture" != "arm64" && "$architecture" != "x86_64" ]]; then
  echo "Usage: build_macos.sh arm64|x86_64" >&2
  exit 2
fi
if [[ "$(uname -s)" != "Darwin" || "$(uname -m)" != "$architecture" ]]; then
  echo "Build on matching macOS hardware; cross-building is not supported." >&2
  exit 2
fi
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
root="$(cd "$script_dir/../.." && pwd)"
python="$root/.venv/bin/python"
if [[ "${SKIP_TESTS:-0}" != "1" ]]; then
  "$python" -m pytest "$root/tests"
fi
"$python" -m compileall -q "$root/src"
"$python" -m PyInstaller --noconfirm \
  --distpath "$root/dist/release-macos" \
  --workpath "$root/build/release-macos" \
  "$script_dir/PichAnalysis.spec"
version="$("$python" -c 'from pichanalysis.version import __version__; print(__version__)')"
staging="$(mktemp -d)"
app="$root/dist/release-macos/PichAnalysis.app"
ditto "$app" "$staging/PichAnalysis.app"
ln -s /Applications "$staging/Applications"
mkdir -p "$root/release_artifacts"
hdiutil create -volname "PichAnalysis" -srcfolder "$staging" -format UDZO \
 "$root/release_artifacts/PichAnalysis-$version-macOS-$architecture.dmg"
echo "Full macOS disk image prepared. Staging directory: $staging"
