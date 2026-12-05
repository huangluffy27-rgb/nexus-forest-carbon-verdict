"""
全时间窗 GEDI L4A 真实足迹的最终统计 + 区间估计。

回答两个问题：
  1. 项目尺度（1°×1°）全时间窗（2019-04 ~ 2023-12）到底有多少采样支撑？
  2. 195 条轨道能给出多窄的总量区间？（对比此前 2 条轨道给不出区间的教训）

用法：
    python final_stats.py
"""

import csv
import math
import random
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
CSV = HERE / "gedi_footprints_alltime.csv"
AREA_KM2 = 111.32 * math.cos(math.radians(24.5)) * 110.57   # 1°×1° 在 lat24.5
AREA_HA = AREA_KM2 * 100
FOOT_KM2 = math.pi * 0.0125 ** 2                            # 足迹直径 25 m
N_BOOT = 5000
SEED = 20261205


def orbit_of(name):
    for p in name.split("_"):
        if p.startswith("O") and p[1:].isdigit():
            return int(p[1:])
    return None


def load():
    """返回合格足迹的 (orbit, agbd) 列表。"""
    out = []
    with open(CSV, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r["quality_flag"] != "1" or r["degrade_flag"] != "0":
                continue
            out.append((orbit_of(r["granule"]), float(r["agbd"])))
    return out


def pct(xs, p):
    xs = sorted(xs)
    k = (len(xs) - 1) * p
    lo, hi = int(math.floor(k)), int(math.ceil(k))
    return xs[lo] + (xs[hi] - xs[lo]) * (k - lo)


def main():
    data = load()
    n = len(data)
    mean = sum(v for _, v in data) / n
    sd = math.sqrt(sum((v - mean) ** 2 for _, v in data) / n)
    orbits = sorted({o for o, _ in data})
    print(f"===== 全时间窗 GEDI L4A 最终统计 =====\n")
    print(f"AOI 面积           {AREA_KM2:.0f} km²")
    print(f"合格足迹           {n}")
    print(f"不同轨道数         {len(orbits)}")
    print(f"直接观测面积占比   {n * FOOT_KM2 / AREA_KM2 * 100:.3f}%")
    print(f"agbd 均值          {mean:.1f} Mg/ha  (sd {sd:.1f})")
    print(f"agbd 中位数        {sorted(v for _, v in data)[n//2]:.1f}")
    print(f"总量点估计         {mean * AREA_HA / 1e6:.2f} 百万吨\n")

    # ① iid bootstrap（乐观下界，忽略空间聚类）
    rng = random.Random(SEED)
    y = [v for _, v in data]
    boot = [sum(rng.choices(y, k=n)) / n for _ in range(N_BOOT)]
    lo, hi = pct(boot, 0.025), pct(boot, 0.975)
    print("① iid bootstrap（乐观）")
    print(f"   95% 区间 [{lo:.1f}, {hi:.1f}] Mg/ha  相对 ±{(hi - lo) / 2 / mean * 100:.2f}%\n")

    # ② 轨道聚类 bootstrap（诚实：以轨道为抽样单元，可估簇间方差）
    by_orbit = defaultdict(list)
    for o, v in data:
        by_orbit[o].append(v)
    items = sorted(by_orbit.items())          # [(orbit, [agbd...])] 按 orbit 号排序
    m = len(items)
    weights = [len(vs) for _, vs in items]    # 每条轨道的足迹数（加权权重）
    weighted = [sum(vs) / len(vs) for _, vs in items]   # 每条轨道的均值
    boot2 = []
    for _ in range(N_BOOT):
        idx = [rng.randrange(m) for _ in range(m)]
        # 按足迹数加权：重抽轨道后，以各轨道足迹数加权
        s = sum(weights[i] * weighted[i] for i in idx)
        w = sum(weights[i] for i in idx)
        boot2.append(s / w)
    lo2, hi2 = pct(boot2, 0.025), pct(boot2, 0.975)
    print(f"② 轨道聚类 bootstrap（诚实，{m} 条轨道）")
    print(f"   95% 区间 [{lo2:.1f}, {hi2:.1f}] Mg/ha  相对 ±{(hi2 - lo2) / 2 / mean * 100:.2f}%\n")

    # ③ 每轨道均值分布摘要
    tm_sorted = sorted(weighted)
    print("③ 轨道均值分布（Mg/ha）")
    print(f"   最小 {tm_sorted[0]:.1f}  25% {pct(tm_sorted, 0.25):.1f}  中位 {pct(tm_sorted, 0.5):.1f}"
          f"  75% {pct(tm_sorted, 0.75):.1f}  最大 {tm_sorted[-1]:.1f}")

    # ④ 单边 95% 下界（签发判据：真实储量不低于某值）
    # 用轨道聚类 bootstrap 的经验 5% 分位
    lower5 = pct(boot2, 0.05)
    print(f"\n④ 单边 95% 下界 {lower5:.1f} Mg/ha → 总量下界 {lower5 * AREA_HA / 1e6:.2f} 百万吨")
    print(f"   即：有 95% 把握真实总量不低于 {lower5 / mean * 100:.1f}% 的点估计")


if __name__ == "__main__":
    main()
