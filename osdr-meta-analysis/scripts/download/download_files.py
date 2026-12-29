"""Downloads the OSDR files listed in manifest/osdr-files.tsv to work/downloads/<accession>/.

Every file is checked against the size and SHA-256 checksum of the manifest; a file that is
already present with the right checksum is not downloaded again. Archives with a value in the
column "unpack" are extracted to work/downloads/<accession>/extracted/ (member names without their
folders): every member for "yes", else the members whose name matches the pattern given there.

Usage: python download_files.py [--accession OSD-N ...] [--parallel N]
"""
import argparse
import csv
import fnmatch
import gzip
import hashlib
import shutil
import sys
import tarfile
import time
import urllib.request
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "work" / "downloads"
USER_AGENT = "mitochondria-spacebio (file download)"


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def unpack(path, pattern):
    out = path.parent / "extracted"
    out.mkdir(exist_ok=True)

    def wanted(name):
        return name and not name.startswith("._") and (pattern == "yes" or fnmatch.fnmatch(name, pattern))

    if path.name.endswith(".zip"):
        with zipfile.ZipFile(path) as archive:
            for member in archive.infolist():
                name = member.filename.replace("\\", "/").split("/")[-1]
                if member.is_dir() or not wanted(name):
                    continue
                with archive.open(member) as source, open(out / name, "wb") as target:
                    shutil.copyfileobj(source, target)
    elif path.name.endswith((".tar.gz", ".tgz")):
        with tarfile.open(path) as archive:
            for member in archive:
                name = member.name.split("/")[-1]
                if not member.isfile() or not wanted(name):
                    continue
                with archive.extractfile(member) as source, open(out / name, "wb") as target:
                    shutil.copyfileobj(source, target)
    else:
        with gzip.open(path, "rb") as source, open(out / path.name[:-3], "wb") as target:
            shutil.copyfileobj(source, target)


def fetch(row):
    path = OUT / row["accession"] / row["file_name"]
    path.parent.mkdir(parents=True, exist_ok=True)
    if not (path.exists() and sha256(path) == row["sha256"]):
        part = path.with_name(path.name + ".part")
        for attempt in range(3):
            try:
                request = urllib.request.Request(row["url"], headers={"User-Agent": USER_AGENT})
                with urllib.request.urlopen(request, timeout=300) as response, open(part, "wb") as target:
                    shutil.copyfileobj(response, target)
                break
            except OSError as error:
                if attempt == 2:
                    return f"FAILED {row['accession']} {row['file_name']}: {error}"
                time.sleep(20 * (attempt + 1))
        if sha256(part) != row["sha256"]:
            return f"FAILED {row['accession']} {row['file_name']}: checksum differs from the manifest"
        part.replace(path)
    if row["unpack"]:
        unpack(path, row["unpack"])
    return ""


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--accession", nargs="*")
    parser.add_argument("--parallel", type=int, default=3)
    args = parser.parse_args()
    with open(ROOT / "manifest" / "osdr-files.tsv", newline="") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if not args.accession or r["accession"] in args.accession]
    with ThreadPoolExecutor(args.parallel) as pool:
        failed = [message for message in pool.map(fetch, rows) if message]
    print("\n".join(failed))
    print(f"{len(rows) - len(failed)} of {len(rows)} files present and verified")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
