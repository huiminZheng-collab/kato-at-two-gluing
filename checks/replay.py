"""Run the three finite checks separately and compare their full transcripts."""
from pathlib import Path
import subprocess
import sys

if not __debug__:
    raise SystemExit("Assertions required. Remove optimization flags.")
root = Path(__file__).resolve().parent
for name in ("full", "normal", "points"):
    cmd = [sys.executable, "-I", "-B", name + ".py"]
    observed = subprocess.check_output(cmd, cwd=root, text=True, encoding="utf-8")
    expected = (root / (name + ".out")).read_text(encoding="utf-8")
    if observed != expected:
        raise SystemExit("Unexpected transcript for " + name)
    print(name, "PASS", len(observed.splitlines()), "lines")
print("All finite checks passed.")
