"""Cold replay for #851; only A374 in the same directory is needed."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

a = run_path(str(Path(__file__).with_name("t-tool-2026-caterpillar-density.py")))
hlo = F(8660254, 10**7)
rhi = F(8819172, 10**7)
Dhi = F(2301, 10**6)
r2, d = a["R2"], a["DELTA"]
assert hlo * hlo < a["H2"] < r2 < rhi * rhi
assert 3 * (2 * rhi * d + d * d) < Dhi**2
assert 2 * Dhi < 2 * hlo / 3
assert 2 * Dhi + 36 * d < F(110, 3) * hlo - 36 * rhi
assert a["H2"] * (1 + F(2, 3 * 38))**2 < r2

for n in range(78, 301):
    pin, p = a["plateau_layout"](n)
    assert max(a["edge_squares"](n, pin, p)) == r2
    assert len(pin) == 20 * (n // 39) + (n % 39) // 2
    assert a["small_gap_obstruction"](n, pin) is None
    if n % 39 == 0:
        assert n - len(pin) == 19 * n // 39
        assert a["budget_obstruction"](n, n - len(pin)) == "at least r0"

for n in range(2, 201):
    pin, p = a["half_layout"](n)
    assert n - len(pin) == n // 2
    assert max(a["edge_squares"](n, pin, p)) <= a["H2"] * (1 + F(1, n - 1))**2

assert a["small_gap_obstruction"](3, {0, 1, 2}) == ("consecutive-three", 0, 1, 2)
assert a["small_gap_obstruction"](39, {0, 1, 37, 38}) == ("short-even-gap", 0, 37, 36)
assert a["small_gap_obstruction"](40, {0, 1, 38, 39}) is None  # odd 37, no claim
assert a["small_gap_obstruction"](41, {0, 1, 39, 40}) is None  # even 38
assert a["budget_obstruction"](390, 188) == "strictly above r0+DELTA"
assert a["budget_obstruction"](390, 190) == "at least r0"
assert a["budget_obstruction"](390, 195) == "at least h"

# Check all short words independently for the implication of the scan,
# then many longer gap configurations (both parity choices) analytically.
words = 0
for n in range(1, 14):
    for w in product((0, 1), repeat=n):
        words += 1
        p = {i for i, b in enumerate(w) if b}
        if not a["small_gap_obstruction"](n, p):
            assert len(p) <= F(20 * n, 39) + F(3, 2)
for g in range(2, 200):
    m = g // 2
    # Max profile of an isolated inter-pair block ignoring geometry.
    excess = 2 + (m - 1) - F(g + 1, 2)
    assert excess == (F(1, 2) if g % 2 == 0 else 0)
    if g % 2 == 1 or g >= 38:
        assert excess <= F(g + 1, 78)
print("PASS: 223 plateau layouts, 199 half-budget layouts, "
      f"{words} short words, 198 gap counts; exact Fraction arithmetic.")
