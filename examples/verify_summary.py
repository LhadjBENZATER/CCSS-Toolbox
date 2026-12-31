"""Compare a rerun with the committed study."""
import csv
from pathlib import Path
from math import isclose

def table(path):
    with Path(path).open(encoding="utf8") as handle:
        return list(csv.DictReader(handle))

a=table("results/summary.csv")
b=table("runs/pilot/summary.csv")
assert len(a)==len(b)==24
for r,s in zip(a,b):
    assert r.keys()==s.keys()
    for key in r:
        if key in ("case","solver"):
            assert r[key]==s[key]
        else:
            assert isclose(float(r[key]),float(s[key]),abs_tol=1e-10), (key,r,s)
print("All 24 summary rows match")
