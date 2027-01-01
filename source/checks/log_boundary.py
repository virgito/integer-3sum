"""Check the leading bit example in Sec. 11.1 with rational arithmetic."""
from fractions import Fraction
from math import isqrt
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError('Run without -O')
sys.path.insert(0, str(Path(__file__).resolve().parent.parent /
                        "certificate"))
from model import loglo

x = Fraction(isqrt(2 << 500) + 1, 1 << 250)
lo, hi = loglo(x), -loglo(1/x)
half = Fraction(1, 2)
assert x*x > 2 and (x - Fraction(1, 1<<250))**2 < 2
assert lo < half < hi
assert half - lo == Fraction(1, 1<<78)
print("Input just above sqrt(2) has first log bit 1, lower approximation has bit 0")
print("Exact difference (1/2 - lower approximation) times 2^78 =", (half-lo)*(1<<78))
print("The lower and upper approximations bracket 1/2. The first bit can change.")
