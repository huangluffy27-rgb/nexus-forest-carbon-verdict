"""轨道数 → 区间宽度 的实证关系（用现有 124 轨道，无需下载）。

用"轨道均值标准差"估"用 K 条轨道估计总量"的标准误：se_K = sd(轨道均值)/sqrt(K)。
半宽 = 1.96*se_K。这直接量化"加轨道能收窄多少"，以及"要到 ±10%/±5% 需多少轨道"。
"""

import csv
from collections import defaultdict

import numpy as np

CSV = "gedi_footprints_alltime.csv"


def orbit_of(name):
    for p in name.split("_"):
        if p.startswith("O") and p[1:].isdigit():
            return int(p[1:])
    return None


by = defaultdict(list)
for r in csv.DictReader(open(CSV, encoding="utf-8")):
    if r["quality_flag"] == "1" and r["degrade_flag"] == "0":
        by[orbit_of(r["granule"])].append(float(r["agbd"]))

ids = sorted(by)
means = np.array([np.mean(by[o]) for o in ids])
grand = np.mean(means)
sd_pop = means.std(ddof=1)
M = len(ids)
print(f"轨道 {M} 条，轨道均值 sd = {sd_pop:.1f}，总量均值 = {grand:.1f} Mg/ha")
print("（se_K = sd/sqrt(K)，半宽 = 1.96·se_K；区间 ∝ 1/sqrt(K)）\n")

print(f"{'轨道数K':>8}{'95%半宽(Mg/ha)':>16}{'相对±':>10}")
print("-" * 36)
for K in (10, 20, 30, 31, 40, 60, 80, 100, 124, 150, 200, 320):
    hw = 1.96 * sd_pop / np.sqrt(K)
    print(f"{K:>8}{hw:>15.1f}{hw / grand * 100:>9.1f}%")

need10 = (1.96 * sd_pop / (0.10 * grand)) ** 2
need5 = (1.96 * sd_pop / (0.05 * grand)) ** 2
print(f"\n反推（按 1/sqrt(K)）：")
print(f"  达到 ±10% 约需 {need10:.0f} 条轨道")
print(f"  达到 ±5%  约需 {need5:.0f} 条轨道")
print(f"\n关键：31 条校准轨道 → ±{1.96*sd_pop/np.sqrt(31)/grand*100:.1f}%；"
      f"124 条 → ±{1.96*sd_pop/np.sqrt(124)/grand*100:.1f}%。")
print("轨道数翻倍只收窄 1.41 倍（√2）——边际收益递减，但确实是唯一治本的杠杆。")
