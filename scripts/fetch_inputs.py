"""Retrieve and verify the optional original inputs from their deposited locations."""

from argparse import ArgumentParser
import csv
from hashlib import file_digest
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.request import urlopen
import shutil

root = Path(__file__).resolve().parents[1]
parser = ArgumentParser(description=__doc__)
parser.add_argument("dataset", choices=("cell-reference", "mouse-original", "rat-official"))
args = parser.parse_args()
with (root / "data/upstream_sources.tsv").open(newline="") as stream:
    entries = [r for r in csv.DictReader(stream, delimiter="\t") if r["dataset"] == args.dataset]


def matches(path, wanted_bytes, wanted_hash):
    if not path.is_file() or path.stat().st_size != wanted_bytes:
        return False
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest() == wanted_hash


for entry in entries:
    path = root / entry["target_path"]
    wanted_bytes, wanted_hash = int(entry["bytes"]), entry["sha256"]
    if matches(path, wanted_bytes, wanted_hash):
        print("Verified", path.name)
        continue
    if path.exists():
        raise SystemExit(f"Existing file has a different SHA256 or size: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    print("Downloading", path.name, flush=True)
    with NamedTemporaryFile(dir=path.parent, prefix=".download-", delete=False) as output:
        temp = Path(output.name)
    try:
        with urlopen(entry["url"], timeout=90) as source, temp.open("wb") as output:
            shutil.copyfileobj(source, output, length=1024 * 1024)
        if not matches(temp, wanted_bytes, wanted_hash):
            raise SystemExit(f"Downloaded file has a different SHA256 or size: {path.name}")
        temp.replace(path)
    finally:
        temp.unlink(missing_ok=True)
print("PASS", len(entries), "original assets", args.dataset)
