"""Rebuild the frozen table from the original IRTF text files, offline.

Run python3 extract.py DIRECTORY_OF_SPECTRA. The published table is never modified.
"""
from pathlib import Path
import hashlib
import math
import sys

def extract(folder):
    rows = ["# star center_um sample_um F_lambda_Wm-2um-1 error"]
    for line in Path("SPECTRA.sha256").read_text().splitlines():
        digest, name = line.split()
        raw = (folder / name).read_bytes()
        if hashlib.sha256(raw).hexdigest() != digest:
            raise ValueError(f"Source file differs from the frozen version: {name}")
        for band in ("2.05", "2.20", "2.35"):
            for s in raw.decode(errors="replace").splitlines():
                if not s.strip() or s.startswith("#"):
                    continue
                fields = s.split()[:3]
                if abs(float(fields[0]) - float(band)) > 0.0025:
                    continue
                if all(math.isfinite(float(v)) and float(v) > 0 for v in fields):
                    rows.append(" ".join([Path(name).stem, band, *fields]))
    return ("\n".join(rows) + "\n").encode()

if __name__ == "__main__":
    result = extract(Path(sys.argv[1]))
    if result != Path("colors.tsv").read_bytes():
        raise SystemExit("The reconstructed bytes differ from colors.tsv")
    print("Exact match", hashlib.sha256(result).hexdigest())
