#!/usr/bin/env python3
import csv
import math
import sys
from collections import defaultdict

path = sys.argv[1] if len(sys.argv) > 1 else "build/performance_results.csv"
rows = []
with open(path, newline="", encoding="utf-8") as f:
    reader = csv.DictReader(f)
    for row in reader:
        rows.append(row)

groups = defaultdict(list)
for row in rows:
    groups[(row["type"], row["threads"])].append(float(row["relative_percent"]))

print("type,threads,geomean_relative_percent")
for (typ, threads), values in sorted(groups.items(), key=lambda x: (x[0][0], int(x[0][1]))):
    gm = math.exp(sum(math.log(max(v, 1e-12)) for v in values) / len(values))
    print(f"{typ},{threads},{gm:.6f}")
