"""Download the data from the paper and unpack it into data/.

    python download_data.py                     what you need to make the figures
    python download_data.py raw-experimental    the original meshes, to redo the experimental processing
    python download_data.py --from FOLDER       use archives you already have

Existing files with the same names are replaced.
"""

import argparse
import hashlib
import json
import shutil
import sys
import tarfile
import tempfile
import urllib.error
import urllib.request
from pathlib import Path

from analysis import paths

MANIFEST = paths.ROOT / "data_manifest.json"
NEEDED_FOR_FIGURES = ["simulations", "experimental"]


def checksum(path: Path) -> str:
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def fetch(entry: dict, folder: Path) -> Path:
    if not entry["url"]:
        sys.exit(f"{entry['file']} has not been posted yet. If you have the file, use --from FOLDER.")
    target = folder / entry["file"]
    print(f"Downloading {entry['file']} ({entry['size'] / 1e6:.0f} MB)", flush=True)
    try:
        with urllib.request.urlopen(entry["url"]) as response, target.open("wb") as file:
            shutil.copyfileobj(response, file)
    except (urllib.error.URLError, ConnectionError) as error:
        sys.exit(f"Could not download {entry['url']}: {error}")
    return target


def unpack(archive: Path, entry: dict) -> None:
    if not archive.is_file():
        sys.exit(f"{archive} not found.")
    if archive.stat().st_size != entry["size"] or checksum(archive) != entry["sha256"]:
        sys.exit(f"{archive.name} is damaged or incomplete, so it was not unpacked. Please try again.")
    paths.DATA.mkdir(parents=True, exist_ok=True)
    with tarfile.open(archive) as files:
        try:
            files.extractall(paths.DATA, filter="data")
        except tarfile.FilterError as error:
            sys.exit(f"{archive.name} has a file that would be saved outside {paths.DATA}: {error}")
    print(f"Unpacked {archive.name} into {paths.DATA}")


def main(arguments: list[str] | None = None) -> None:
    manifest = json.loads(MANIFEST.read_text())
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("data", nargs="*", help=f"any of: {', '.join(manifest)}")
    parser.add_argument("--from", dest="folder", type=Path, help="folder with archives you already have")
    args = parser.parse_args(arguments)
    unknown = set(args.data) - set(manifest)
    if unknown:
        parser.error(f"unknown data: {', '.join(sorted(unknown))}. Choose from {', '.join(manifest)}.")

    for name in args.data or NEEDED_FOR_FIGURES:
        entry = manifest[name]
        if args.folder:
            unpack(args.folder / entry["file"], entry)
            continue
        with tempfile.TemporaryDirectory() as folder:
            unpack(fetch(entry, Path(folder)), entry)


if __name__ == "__main__":
    main()
