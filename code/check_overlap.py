"""检查轨道重叠度：同一小格是否被多条不同轨道扫到。

如果大量格子被 >=2 条轨道覆盖，说明我们手里有"同一片林子被多次独立测量"的数据，
可以拿来做两件事：
  1. 扣掉"重复观测噪声"，把区间里虚胖的误差项缩回来（免费提高精度）
  2. 两次不同时间的测量直接相减 = 免费的"生物量增量"真值（碳信用真正要签的东西）
"""

import csv
from collections import defaultdict

CSV = "gedi_footprints_alltime.csv"
CELL = 0.002   # 约 200 m 格子


def orbit_of(name):
    for p in name.split("_"):
        if p.startswith("O") and p[1:].isdigit():
            return int(p[1:])
    return None


cell_orbits = defaultdict(set)       # 格子 -> 不同轨道集合
cell_n = defaultdict(int)            # 格子 -> 足迹数

for r in csv.DictReader(open(CSV, encoding="utf-8")):
    if r["quality_flag"] != "1" or r["degrade_flag"] != "0":
        continue
    lat, lon = float(r["lat"]), float(r["lon"])
    key = (int(lat / CELL), int(lon / CELL))
    cell_orbits[key].add(orbit_of(r["granule"]))
    cell_n[key] += 1

n_cells = len(cell_orbits)
from collections import Counter
dist = Counter(len(v) for v in cell_orbits.values())

print(f"200m 格子总数（有足迹的）: {n_cells}")
print("每格被几条不同轨道覆盖 -> 格子数:")
for k in sorted(dist):
    print(f"  {k:2d} 条轨道: {dist[k]:5d} 格 ({dist[k]/n_cells*100:5.1f}%)")

multi = sum(v for k, v in dist.items() if k >= 2)
print(f"\n被 >=2 条轨道覆盖的格子: {multi} ({multi/n_cells*100:.1f}%)")
print(f"被 >=3 条轨道覆盖的格子: {sum(v for k,v in dist.items() if k>=3)} "
      f"({sum(v for k,v in dist.items() if k>=3)/n_cells*100:.1f}%)")
