"""Compute R(n), the number of reduced arithmetic Latin squares of order n.
Usage: python3 rvalues.py N   -> prints "n R(n)" for every n <= N that the
formulas cover (n = 360 is taken from the dedicated computation in cpp/eng.cpp)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from A3 import R
N = int(sys.argv[1]) if len(sys.argv) > 1 else 100
for n in range(1, N + 1):
    try:
        print(n, 1 if n == 1 else R(n))
    except NotImplementedError:
        print(n, "not covered by the closed formulas")
