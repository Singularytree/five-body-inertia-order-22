"""Reproduce the four archived checks in isolated Python processes."""
import hashlib
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
SCRIPTS = ("Saari5_Check.py", "Saari5_Direct.py", "PositionAudit.py", "NegativeTest.py")


def main():
    if sys.version_info < (3, 10):
        raise SystemExit("Use Python 3.10 or later.")
    for row in (ROOT / "SHA256SUMS").read_text(encoding="ascii").splitlines():
        digest, name = row.split("  ", 1)
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise SystemExit("Checksum mismatch for " + name)
    print("PASS. SHA-256 checksums match.", flush=True)
    if sys.argv[1:] == ["--hashes-only"]:
        return
    if sys.argv[1:]:
        raise SystemExit("Usage: verify.py [--hashes-only]")
    # Direct imports a sibling. Explicitly add the checked project folder.
    driver = ("import runpy,sys; sys.path.insert(0,sys.argv[1]); "
              "runpy.run_path(sys.argv[2],run_name='__main__')")
    transcript = ""
    for name in SCRIPTS:
        heading = "=== " + name + " ===\n"
        print(heading, end="", flush=True)
        result = subprocess.run([sys.executable, "-I", "-B", "-c", driver,
                                 str(ROOT), str(ROOT / name)], cwd=ROOT,
                                stdout=subprocess.PIPE, text=True, check=True)
        print(result.stdout, end="", flush=True)
        transcript += heading + result.stdout
    if transcript != (ROOT / "expected.txt").read_text(encoding="utf-8"):
        raise SystemExit("Output differs from expected.txt. Inspect the transcript.")
    print("PASS. All four outputs match expected.txt.")


if __name__ == "__main__":
    main()
