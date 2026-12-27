"""Run the three field-family tests from an unzipped directory."""
import os
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

if not __debug__:
    raise RuntimeError("Run without -O so the checks execute.")
sys.dont_write_bytecode = True
from complex_orbits import run

# The polynomial is strictly increasing for t > 1. Use exact rational
# endpoints for t and square the interval to certify both table entries.
M = 10**16
a = 12469796037174670
def polynomial(n):
    return n**3 + M*n**2 - 2*M**2*n - M**3

assert polynomial(a) < 0 < polynomial(a+1)
assert a//1000 == 12469796037174
assert a*a//(1000*M) == 15549581320873 == (a+1)**2//(1000*M)
with TemporaryDirectory() as scratch:
    exe = Path(scratch) / "real_orbits"
    source = Path(__file__).resolve().with_name("real_orbits.cpp")
    subprocess.run([os.environ.get("CXX","g++"), "-std=c++17", "-O2", "-Wall", "-Wextra",
                    str(source), "-o", str(exe)], check=True)
    out = subprocess.check_output([str(exe)], text=True)
    print(out, end="")
    lines = [line for line in out.splitlines() if line.startswith("p=")]
    assert len(lines) == 7
    rows = [dict(w.split("=") for w in line.split()) for line in lines]
complex_counts = run(10, 2)
assert complex_counts["nonreal_comparisons"] == 17301
assert complex_counts["nonreal_one_large_comparisons"] == 89
assert complex_counts["nonreal_b"] == 350
def total(key):
    return sum(int(row[key]) for row in rows) + complex_counts[key]
assert total("comparisons") == total("a") + total("b") == 1975798
assert total("b") == 15832
print("Combined counts across boxes (overlap possible)")
for key in ("eligible", "comparisons", "a", "b"):
    print(key, total(key))
