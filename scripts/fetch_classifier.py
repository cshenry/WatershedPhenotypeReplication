#!/usr/bin/env python3
"""Fetch the ModelSEED genome classifier into ./data/ms_classifier/.

Step 4 of docs/SETUP.md. Run it from the repository root:

    python scripts/fetch_classifier.py

KBUtilLib's get_classifier() needs two files that are not in any pip package and
not in any git repository -- the pickle is 638 MiB, well over GitHub's file limit.
They are published by ANL and this script downloads them from there. It is safe to
re-run: a file that is already complete and correct is left alone, and a partial
download is resumed rather than restarted.

Where the files have to go, and why: get_classifier() looks for a directory called
data/ms_classifier by walking UP the directory tree from wherever kbutillib is
installed. With the virtual environment at ./.venv as docs/SETUP.md Step 3
requires, that walk passes .venv/lib/python3.11/site-packages/, then .venv/, and
then reaches the repository root -- so ./data/ms_classifier/ is found. This is the
same mechanism, and the same requirement to use ./.venv, as the two data
repositories in Step 4.
"""

from __future__ import annotations

import hashlib
import os
import sys
import urllib.error
import urllib.request

BASE_URL = "https://bioseed.mcs.anl.gov/~fliu/modelseedpy"

# bioseed.mcs.anl.gov sits behind Cloudflare, which answers 403 Forbidden to the
# default "Python-urllib/3.x" User-Agent -- for every request, with or without a
# Range header. Any User-Agent that does not look like a bare scripting library
# gets through. Do not remove this header: without it every download below fails
# with an HTTP 403 that looks like a permissions problem but is not.
USER_AGENT = "WatershedPhenotypeReplication-setup/1.0"

# size in bytes and md5 of each file, verified 2026-12-18 against both the ANL
# copy and the copy these models were originally built with.
FILES = {
    "knn_ACNP_RAST_full_01_17_2023_features.json": (
        1601367,
        "30de23043ad2bf2312368fa3a689244f",
    ),
    "knn_ACNP_RAST_full_01_17_2023.pickle": (
        669087746,
        "6b125269835a9601634ff23957145447",
    ),
}

DEST = os.path.join("data", "ms_classifier")


def md5_of(path: str) -> str:
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def human(num_bytes: int) -> str:
    return f"{num_bytes / (1024 * 1024):.0f} MiB"


def fetch(name: str, expected_size: int, expected_md5: str) -> bool:
    target = os.path.join(DEST, name)

    if os.path.exists(target) and os.path.getsize(target) == expected_size:
        print(f"  {name}: already present ({human(expected_size)}), verifying...")
        if md5_of(target) == expected_md5:
            print("    md5 OK, skipping download")
            return True
        print("    md5 MISMATCH -- re-downloading from scratch")
        os.remove(target)

    have = os.path.getsize(target) if os.path.exists(target) else 0
    if have > expected_size:
        os.remove(target)
        have = 0
    if have:
        print(f"  {name}: resuming at {human(have)} of {human(expected_size)}")
    else:
        print(f"  {name}: downloading {human(expected_size)}")

    request = urllib.request.Request(
        f"{BASE_URL}/{name}", headers={"User-Agent": USER_AGENT}
    )
    if have:
        request.add_header("Range", f"bytes={have}-")

    try:
        with urllib.request.urlopen(request, timeout=120) as response:
            # A server that ignores Range replies 200 and sends the whole file;
            # appending in that case would corrupt it silently.
            mode = "ab" if (have and response.status == 206) else "wb"
            if have and response.status != 206:
                print("    server ignored the resume request, starting over")
                have = 0
            done = have
            with open(target, mode) as handle:
                while True:
                    chunk = response.read(1 << 20)
                    if not chunk:
                        break
                    handle.write(chunk)
                    done += len(chunk)
                    pct = 100.0 * done / expected_size
                    sys.stdout.write(f"\r    {human(done)} / {human(expected_size)}  ({pct:.0f}%)")
                    sys.stdout.flush()
            sys.stdout.write("\n")
    except urllib.error.HTTPError as err:
        if have and err.code in (403, 416, 501):
            # The resume was refused. Start the file again rather than leaving a
            # partial file that would be resumed, and refused, forever.
            print(f"    resume refused (HTTP {err.code}) -- starting this file again")
            os.remove(target)
            return fetch(name, expected_size, expected_md5)
        print(f"    FAILED: {err}")
        print("    Re-run this script; it resumes where it stopped.")
        return False
    except Exception as err:  # noqa: BLE001 - report and let the caller decide
        print(f"    FAILED: {err}")
        print("    Re-run this script; it resumes where it stopped.")
        return False

    size = os.path.getsize(target)
    if size != expected_size:
        print(f"    FAILED: got {size} bytes, expected {expected_size}")
        print("    Re-run this script; it resumes where it stopped.")
        return False
    print("    verifying md5...")
    if md5_of(target) != expected_md5:
        print("    FAILED: md5 does not match. Delete the file and re-run.")
        return False
    print("    md5 OK")
    return True


def main() -> int:
    if not os.path.isdir("scripts") or not os.path.isfile("requirements.txt"):
        print(
            "Run this from the repository root (the directory holding "
            "requirements.txt and scripts/).",
            file=sys.stderr,
        )
        return 2

    os.makedirs(DEST, exist_ok=True)
    print(f"Fetching the ModelSEED genome classifier into ./{DEST}/")
    print("The pickle is 638 MiB -- this takes a few minutes on a normal connection.\n")

    ok = True
    for name, (size, checksum) in FILES.items():
        if not fetch(name, size, checksum):
            ok = False

    print()
    if ok:
        print(f"Done. Both files are in ./{DEST}/ and verified.")
        return 0
    print("At least one file did not download cleanly. Re-run this script.")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
