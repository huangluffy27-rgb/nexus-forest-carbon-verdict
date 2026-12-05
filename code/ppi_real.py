"""
真实 GEDI 足迹的 PPI 总量估计 + 空间偏倚诊断 + 签发判据闭环。

输入：gedi_footprints_alltime.csv（合格足迹，5.31 万个 / 124 条轨道）

核心发现（本轮）：
  合格足迹在空间上偏向低生物量区（云遮挡 → 高生物量区合格足迹被系统性剔除），
  导致「足迹加权均值」系统性低于「面积加权均值」约 13%。这正是 PPI / 加权要校正的
  协变量偏移，也是"不能用足迹均值直接估总量"的可复算证据。

输出：
  1. 三个口径的均值（足迹加权 / 面积加权 / PPI 校正）
  2. 轨道聚类 bootstrap 区间（label-only，足迹加权口径）
  3. 保守的签发判据（用偏低的足迹均值下界，保证不乐观）

用法：
    python ppi_real.py
"""

import csv
import math
import random
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CSV = HERE / "gedi_footprints_alltime.csv"
AREA_KM2 = 111.32 * math.cos(math.radians(24.5)) * 110.57   # 1°×1° 在 lat24.5
AREA_HA = AREA_KM2 * 100
N_BOOT = 5000
SEED = 20261205
TOL = 0.10        # 容忍度：允许高估不超过 10%
BIAS = 0.9        # 合成模型系统性低估系数（f = BIAS * g）
GRID = 0.05       # 网格场分辨率（度，≈5 km）


def orbit_of(name):
    for p in name.split("_"):
        if p.startswith("O") and p[1:].isdigit():
            return int(p[1:])
    return None


def load():
    rows = []
    with open(CSV, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r["quality_flag"] != "1" or r["degrade_flag"] != "0":
                continue
            rows.append((orbit_of(r["granule"]), float(r["lat"]),
                         float(r["lon"]), float(r["agbd"])))
    return rows


def build_grid_field(rows):
    """5 km 网格均值场 g(x)；空桶用全局均值填充。返回足迹点 g_i、全 AOI 网格均值。"""
    nlat = nlon = int(round(1.0 / GRID))
    buckets = defaultdict(list)
    idx = np.zeros(len(rows), dtype=int)
    for i, r in enumerate(rows):
        li = min(max(int((r[1] - 24.0) / GRID), 0), nlat - 1)
        lo = min(max(int((r[2] - 100.0) / GRID), 0), nlon - 1)
        buckets[(li, lo)].append(r[3])
        idx[i] = li * nlon + lo
    field = np.full(nlat * nlon, np.nan)
    for (li, lo), vs in buckets.items():
        field[li * nlon + lo] = np.mean(vs)
    gmean = np.nanmean(field)
    field = np.where(np.isnan(field), gmean, field)
    return field[idx], field.mean()


def pct(xs, p):
    xs = sorted(xs)
    k = (len(xs) - 1) * p
    lo, hi = int(math.floor(k)), int(math.ceil(k))
    return xs[lo] + (xs[hi] - xs[lo]) * (k - lo)


def track_boot(orbit_to_vals, rng, footprint_weighted=True):
    """轨道聚类 bootstrap：重采样轨道，按足迹数加权（或轨道等权），返回均值分布。"""
    ids = sorted(orbit_to_vals)
    means = [sum(orbit_to_vals[o]) / len(orbit_to_vals[o]) for o in ids]
    ws = [len(orbit_to_vals[o]) if footprint_weighted else 1.0 for o in ids]
    m = len(ids)
    out = []
    for _ in range(N_BOOT):
        idx = [rng.randrange(m) for _ in range(m)]
        out.append(sum(ws[i] * means[i] for i in idx) / sum(ws[i] for i in idx))
    return out


def main():
    rows = load()
    n = len(rows)
    y = np.array([r[3] for r in rows])
    mean_y = y.mean()

    g_i, grid_mean = build_grid_field(rows)
    f_i = BIAS * g_i                     # 合成有偏预测
    resid = y - f_i
    r2 = 1 - ((y - g_i) ** 2).sum() / ((y - mean_y) ** 2).sum()

    by = defaultdict(list)
    br = defaultdict(list)
    for i, r in enumerate(rows):
        by[r[0]].append(y[i])
        br[r[0]].append(resid[i])

    rng = random.Random(SEED)

    # ① label-only：足迹加权均值（偏倚）
    boot_y = track_boot(by, rng, footprint_weighted=True)
    lo, hi = pct(boot_y, 0.025), pct(boot_y, 0.975)

    # ② PPI：mean_f_all + 足迹加权残差（合成 f 下的校正）
    boot_r = track_boot(br, rng, footprint_weighted=True)
    m_ppi = BIAS * grid_mean + np.mean(boot_r)
    lo_p, hi_p = BIAS * grid_mean + pct(boot_r, 0.025), BIAS * grid_mean + pct(boot_r, 0.975)

    print("===== 真实足迹 PPI 闭环（含空间偏倚诊断）=====\n")
    print(f"合格足迹 {n}，轨道 {len(by)} 条，AOI {AREA_KM2:.0f} km²")
    print(f"合成预测 f=0.9·(5km网格场)，网格场 R²={r2:.3f}\n")

    print("—— 三个口径的均值 ——")
    print(f"① 足迹加权均值（label-only）  {mean_y:6.1f} Mg/ha")
    print(f"② 面积加权均值（网格等权）    {grid_mean:6.1f} Mg/ha")
    print(f"③ PPI 校正（合成 f + 残差）   {m_ppi:6.1f} Mg/ha")
    print(f"\n空间偏倚：足迹均值较面积加权低 {(mean_y - grid_mean)/grid_mean*100:+.1f}%")
    print("  （云遮挡 → 高生物量区合格足迹被系统性剔除，足迹偏向低生物量）\n")

    print("—— 区间（95%，轨道聚类 bootstrap）——")
    print(f"label-only（足迹加权） 均值 {mean_y:.1f}  区间 [{lo:.1f}, {hi:.1f}]  相对 ±{(hi-lo)/2/mean_y*100:.2f}%")
    print(f"PPI（合成 f）          均值 {m_ppi:.1f}  区间 [{lo_p:.1f}, {hi_p:.1f}]  相对 ±{(hi_p-lo_p)/2/m_ppi*100:.2f}%")
    print("  ⚠ PPI 区间依赖合成 f 的质量；精确校正足迹偏倚需云覆盖等协变量（本文未接入）\n")

    # 签发判据：保守用偏低的足迹均值下界（保证不乐观）
    lower = pct(boot_y, 0.05)
    total_est = mean_y * AREA_HA / 1e6
    total_lower = lower * AREA_HA / 1e6
    print("—— 签发判据（保守，用足迹均值单边 95% 下界）——")
    print(f"足迹均值总量 {total_est:.2f} 百万吨，单边 95% 下界 {total_lower:.2f} 百万吨")
    print(f"即：有 95% 把握真实总量不低于 {total_lower:.2f} 百万吨（真实面积加权更高）\n")

    print(f"申报值（百万吨）  判据（下界 ≥ 申报×(1-{TOL:.0%})）  结果")
    print("-" * 60)
    for claim in (85, 90, 95, 100):
        need = claim * (1 - TOL)
        ok = total_lower >= need
        print(f"  {claim:>6}          {total_lower:.1f} ≥ {need:.1f}              "
              f"{'✅ 能签发' if ok else '❌ 不能签发'}")


if __name__ == "__main__":
    main()
