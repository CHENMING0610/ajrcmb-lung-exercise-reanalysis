"""Verify frozen and staged data using the tracked SHA256 manifest."""

from hashlib import sha256
from pathlib import Path

root = Path(__file__).resolve().parents[1]
entries = (root / "data/SHA256SUMS").read_text().splitlines()
for line in entries:
    expected, relative = line.split("  ", 1)
    actual = sha256((root / relative).read_bytes()).hexdigest()
    if actual != expected:
        raise SystemExit(f"Checksum mismatch for {relative}: {actual}")
print(f"PASS {len(entries)} frozen and derived input files")
