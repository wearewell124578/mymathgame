"""Replay the draft 44 checks from any directory, Python >= 3.10."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def verify():
    entries = (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    for line in entries:
        expected, name = line.split("  ", 1)
        data = (ROOT / name).read_bytes().replace(b"\r\n", b"\n")
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError(f"SHA256 mismatch for {name}")
    print("Verified SHA256 for", len(entries), "files", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true", help="check the manifest before running")
    parser.add_argument("--verify-only", action="store_true", help="only check the manifest")
    parser.add_argument("--new-only", action="store_true", help="only run the 11 draft 44 scripts")
    args = parser.parse_args()
    if args.verify or args.verify_only:
        verify()
    if args.verify_only:
        return
    if sys.version_info < (3, 10) or not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        raise RuntimeError("Use Python 3.10 or later with assertions enabled.")
    scripts = [s for s in (HERE / "draft44.txt").read_text().splitlines()
               if s and not s.startswith("#")]
    assert len(scripts) == len(set(scripts)) == 83
    if args.new_only:
        scripts = scripts[:11]
    for i, name in enumerate(scripts, 1):
        start = time.monotonic()
        print(f"\n[{i}/{len(scripts)}] {name}", flush=True)
        subprocess.run([sys.executable, "-B", name], cwd=HERE, check=True,
                       env={**os.environ, "PYTHONIOENCODING": "utf-8"})
        print(f"PASS {name} in {time.monotonic() - start:.2f}s", flush=True)
    print(f"\nPassed {len(scripts)} finite checks. The general proofs require separate review.")


if __name__ == "__main__":
    main()

