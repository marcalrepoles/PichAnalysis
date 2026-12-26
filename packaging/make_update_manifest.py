"""Produce the public update manifest from completed full installers."""
import argparse
from datetime import date
import json
from pathlib import Path

from pichanalysis.core.updates import MANIFEST, TARGETS, asset_url, file_sha256, installer_name, stable_version
from pichanalysis.version import __version__


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("artifact_directory", type=Path)
    parser.add_argument("--tag", required=True)
    parser.add_argument("--date", required=True, type=date.fromisoformat)
    parser.add_argument("--notes", required=True, type=Path)
    args = parser.parse_args()
    stable_version(__version__)
    if args.tag != f"v{__version__}":
        parser.error("The tag must match the canonical application version.")
    installers = []
    for system, arch in sorted(TARGETS):
        name = installer_name(__version__, system, arch)
        path = args.artifact_directory / name
        if not path.is_file():
            continue
        checksum = file_sha256(path)
        if not path.stat().st_size:
            parser.error(f"Empty installer: {name}")
        installers.append(dict(os=system, arch=arch, name=name, url=asset_url(args.tag,name),
                               size=path.stat().st_size, sha256=checksum))
    if not installers:
        parser.error("No complete installer matches this version.")
    payload = dict(schema_version=1, version=__version__, release_date=args.date.isoformat(),
                   notes=args.notes.read_text(encoding="utf-8"), installers=installers)
    with (args.artifact_directory / MANIFEST).open("x", encoding="utf-8") as stream:
        json.dump(payload, stream, indent=2, ensure_ascii=False)


if __name__ == "__main__":
    main()
