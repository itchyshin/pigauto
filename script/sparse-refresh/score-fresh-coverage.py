import argparse
import csv
from pathlib import Path
from statistics import mean

parser = argparse.ArgumentParser(description="Score the fixed upper-endpoint rule.")
parser.add_argument("results", type=Path)
parser.add_argument("output", type=Path)
args = parser.parse_args()

with args.results.open() as file:
    rows = list(csv.DictReader(file))
assert len(rows) == 3600
assert {r["panel"] for r in rows} == {str(i) for i in range(101,107)}
for r in rows:
    assert r["refresh"] == "3"
    for key in ("truth", "lower", "upper", "min_ess", "max_rhat"):
        r[key] = float(r[key])
    assert r["upper"] > r["lower"]
    r["largest"] = r["largest"] == "TRUE"

def describe(group):
    tail = [r for r in group if r["largest"]]
    def count(group, upper):
        return sum(r["lower"] <= r["truth"] <= r[upper] for r in group)
    for sample in (group, tail):
        print(f"{count(sample, 'upper')}/{len(sample)} -> "
              f"{count(sample, 'extended_upper')}/{len(sample)}", end="; ")
    print("targeted", sum(r["target"] for r in group),
          "relative mean width gain", mean(r["extended_upper"]-r["upper"] for r in group) /
          mean(r["upper"]-r["lower"] for r in group))

for panel in sorted({r["panel"] for r in rows}):
    group = [r for r in rows if r["panel"] == panel]
    assert len(group) == 600 and sum(r["largest"] for r in group) == 30
    assert len({r["species"] for r in group}) == 600
    for rank, r in enumerate(sorted(group, key=lambda r: (-r["upper"],r["species"]))):
        r["target"] = rank < 120
        r["extended_upper"] = r["upper"] + .20 * (r["upper"]-r["lower"]) if r["target"] else r["upper"]
        assert (r["extended_upper"] == r["upper"]) == (not r["target"])
    print(panel, group[0]["passed"], group[0]["min_ess"], group[0]["max_rhat"], end="; ")
    describe(group)

print("all", end="; ")
describe(rows)
passed = [r for r in rows if r["passed"] == "TRUE"]
if passed and len(passed) != len(rows):
    print("passing panels only", end="; ")
    describe(passed)

with args.output.open("w", newline="") as file:
    writer = csv.DictWriter(file, rows[0].keys())
    writer.writeheader()
    writer.writerows(rows)
