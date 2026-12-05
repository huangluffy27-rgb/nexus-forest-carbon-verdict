"""
用真实 GEDI 足迹做一次"仅标签"的总量区间估计，回答：
    128 个合格足迹，能给出多窄的区间？

用法：
    python real_interval.py
"""

import csv
import math
import random
import statistics
from pathlib import Path

HERE = Path(__file__).resolve().parent
CSV = HERE / "gedi_footprints.csv"

AOI = (100.0, 24.0, 101.0, 25.0)          # min_lon, min_lat, max_lon, max_lat
AREA_KM2 = 111.32 * math.cos(math.radians(24.5)) * 110.57
AREA_HA = AREA_KM2 * 100
N_BOOT = 5000
SEED = 20261205


def load():
    rows = []
    with open(CSV, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            lon, lat = float(r["lon"]), float(r["lat"])
            if not (AOI[0] <= lon <= AOI[2] and AOI[1] <= lat <= AOI[3]):
                continue
            if int(r["quality_flag"]) != 1 or int(r["degrade_flag"]) != 0:
                continue
            rows.append((r["granule"], float(r["agbd"])))
    return rows


def pct(xs, p):
    xs = sorted(xs)
    k = (len(xs) - 1) * p
    lo, hi = int(math.floor(k)), int(math.ceil(k))
    return xs[lo] + (xs[hi] - xs[lo]) * (k - lo)


def main():
    rows = load()
    y = [v for _, v in rows]
    n = len(y)
    if n < 3:
        raise SystemExit(f"合格足迹只有 {n} 个，样本太少")

    mean = statistics.mean(y)
    sd = statistics.pstdev(y)
    print(f"AOI {AREA_KM2:.0f} km²，合格足迹 n = {n}")
    print(f"agbd 均值 {mean:.1f}  sd {sd:.1f}  中位 {statistics.median(y):.1f}")
    print(f"总量点估计 {mean * AREA_HA / 1e6:.2f} 百万吨生物量\n")

    # ① 独立同分布 bootstrap（乐观，忽略空间聚类）
    rng = random.Random(SEED)
    boot = []
    for _ in range(N_BOOT):
        s = [y[rng.randrange(n)] for _ in range(n)]
        boot.append(statistics.mean(s))
    lo, hi = pct(boot, 0.025), pct(boot, 0.975)
    print("① iid bootstrap（乐观）")
    print(f"   95% 区间 [{lo:.1f}, {hi:.1f}] Mg/ha")
    print(f"   相对宽度 ±{(hi - lo) / 2 / mean * 100:.1f}%\n")

    # ② 按轨道（granule）聚类：只有 2 条轨道，方差几乎无法估计
    by_track = {}
    for g, v in rows:
        by_track.setdefault(g, []).append(v)
    print("② 轨道聚类（诚实）")
    for g, vs in by_track.items():
        print(f"   {g[-24:]}  n={len(vs):3d}  均值 {statistics.mean(vs):.1f}")
    tm = [statistics.mean(v) for v in by_track.values()]
    print(f"   仅 {len(tm)} 条轨道 → 有效区间 [{min(tm):.1f}, {max(tm):.1f}] Mg/ha")
    print(f"   相对宽度 ±{(max(tm) - min(tm)) / 2 / mean * 100:.1f}%\n")

    # ③ 达到 ±10% 需要多少足迹（iid 假设下）
    need = (1.96 * sd / (0.10 * mean)) ** 2
    print(f"③ 若 iid 成立，达到 ±10% 需约 {need:.0f} 个足迹")


if __name__ == "__main__":
    main()
