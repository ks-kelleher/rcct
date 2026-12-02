"""Generate exact spatial edge samples for the bounded trimmed cylinder."""
from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path

p = ArgumentParser()
p.add_argument("--check", action="store_true")
args = p.parse_args()
rows = []
for edge in range(12):
    q = edge % 4
    for t in (Fraction(0), Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), Fraction(1)):
        # Complex division (1+it)/(1-it) gives the rational rotation.
        s = t if edge < 8 else Fraction(0)
        dx = 1 / (1 + s * s)
        a, b = 2 * dx - 1, 2 * s * dx
        x, y = [(a, b), (-b, a), (-a, -b), (b, -a)][q]
        z = Fraction(0) if edge < 4 else (2 + x) * (1 if edge < 8 else t)
        values = (t, x, y, z)
        rows.append("\t".join(map(str, (edge, *(n for v in values for n in (v.numerator, v.denominator))))))
data = ("\n".join(rows) + "\n").encode()
path = Path(__file__).resolve().parents[1] / "tests/fixtures/trimmed_cylinder.tsv"
if args.check:
    if path.read_bytes() != data:
        raise SystemExit("trimmed cylinder fixture differs")
else:
    path.write_bytes(data)
