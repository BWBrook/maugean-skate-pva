#!/usr/bin/env python3
# /// script
# requires-python = ">=3.12"
# dependencies = []
# ///
"""Verify historical public inputs, optionally fetching missing files only."""
import argparse
import csv
import hashlib
from pathlib import Path
import shutil
import tempfile
from urllib.parse import urlparse
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data-raw" / "epa"
ORIGINS = {"epa.tas.gov.au", "www.utas.edu.au", "www.frdc.com.au"}


def check(path, expected):
    with path.open("rb") as file:
        digest = hashlib.file_digest(file, "sha256").hexdigest()
    if digest != expected:
        raise ValueError(f"Source version differs for {path.name}, got {digest}")


def verify(fetch=False):
    with (ROOT / "data" / "source-manifest.csv").open() as file:
        sources = list(csv.DictReader(file))
    for src in sources:
        name, url = src["filename"], src["source_url"]
        if Path(name).name != name or urlparse(url).scheme != "https" or urlparse(url).hostname not in ORIGINS:
            raise ValueError("Invalid public source")
        path = RAW / name
        if not path.exists() and fetch:
            RAW.mkdir(exist_ok=True, parents=True)
            # Verify before accepting a new file. Never overwrite the cache.
            with tempfile.TemporaryDirectory(dir=RAW) as temp:
                partial = Path(temp) / name
                with urlopen(url, timeout=120) as response, partial.open("wb") as dst:
                    shutil.copyfileobj(response, dst)
                check(partial, src["sha256"])
                path.hardlink_to(partial)
        check(path, src["sha256"])
        print(f"Verified {name}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true", help="Download missing files into data-raw/epa")
    verify(parser.parse_args().fetch)
