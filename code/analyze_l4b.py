"""新独立数据源试验：GEDI L4B 1km 生物量网格 vs 现用 Sentinel-2 4波段。

问题：真实 95% 区间卡在 ±12.7%，缺口只能靠新数据填。
L4B 提供 AOI 全网格 1km AGB（激光足迹 + 辅助数据建模），比单时相 4 波段光学密。

做三件事：
  1. 覆盖度对比：L4B MU 直接当密集预测 f，K=50 子抽样覆盖率检验（同 calibrate_holdout）
  2. 检测率诊断 + 逆概率加权校准（同 calibrate_detection，但 f 换成 L4B）
  3. 诚实性检查：L4B 由同一批足迹建模而来，残差会被系统性压低 → 报告口径

用法：python analyze_l4b.py [--reps 40]
"""

import argparse
import csv
import math
import random
from collections import defaultdict
from pathlib import Path

import numpy as np
import rasterio
from pyproj import Transformer
from rasterio.windows import from_bounds

HERE = Path(__file__).resolve().parent
CSV_S2 = HERE / "footprints_s2.csv"
CSV_GEDI = HERE / "gedi_footprints_alltime.csv"
L4B_MU = Path("D:/S2_L2A/GEDI_L4B/L4B_MU.tif")
LON0, LAT0, LON1, LAT1 = 100.0, 24.31, 101.0, 25.0
B = 1500
SEED = 20261205


def load_footprints():
    rows = list(csv.DictReader(open(CSV_S2, encoding="utf-8")))
    lat = np.array([float(r["lat"]) for r in rows])
    lon = np.array([float(r["lon"]) for r in rows])
    y = np.array([float(r["agbd"]) for r in rows])
    return lat, lon, y


def load_tracks():
    tr = []
    for r in csv.DictReader(open(CSV_GEDI, encoding="utf-8")):
        if r["quality_flag"] != "1" or r["degrade_flag"] != "0":
            continue
        lat, lon = float(r["lat"]), float(r["lon"])
        if not (LON0 <= lon <= LON1 and LAT0 <= lat <= LAT1):
            continue
        o = -1
        for p in r["granule"].split("_"):
            if p.startswith("O") and p[1:].isdigit():
                o = int(p[1:])
                break
        tr.append(o)
    return tr


def read_l4b():
    with rasterio.open(L4B_MU) as src:
        tf, crs = src.transform, src.crs
        tr = Transformer.from_crs("EPSG:4326", crs, always_xy=True)
        xs, ys = [], []
        for lo, la in ((LON0, LAT0), (LON0, LAT1), (LON1, LAT0), (LON1, LAT1)):
            x, yy = tr.transform(lo, la)
            xs.append(x)
            ys.append(yy)
        win = from_bounds(min(xs), min(ys), max(xs), max(ys), src.transform)
        mu = src.read(1, window=win)
        tf = src.window_transform(win)
        print(f"L4B MU: {src.width}x{src.height} {crs} res={src.res[0]:.0f}m nodata={src.nodata}")
        print(f"AOI 窗口 {mu.shape}，窗口内有效 {int(((mu > 0) & (mu < 1e4)).sum())}")
    return mu, tf, crs


def sample_cells(mu, tf, lat, lon):
    """把经纬度投影到 L4B 的等积网格后取最近像元。"""
    tr = Transformer.from_crs("EPSG:4326", "EPSG:6933", always_xy=True)
    x, y = tr.transform(lon, lat)
    inv = ~tf
    cols, rows = inv * (x, y)
    rows = np.clip(np.round(rows).astype(int), 0, mu.shape[0] - 1)
    cols = np.clip(np.round(cols).astype(int), 0, mu.shape[1] - 1)
    return mu[rows, cols], None


def boot_t(resid_by_track, rng, weights=None):
    ids = sorted(resid_by_track)
    ns = np.array([len(resid_by_track[o]) for o in ids], dtype=float)
    if weights is None:
        om = np.array([np.mean(resid_by_track[o]) for o in ids])
        wt = ns
    else:
        om = np.array([np.mean(resid_by_track[o]) for o in ids])
        wt = np.array([weights[o] for o in ids])
    rbar = float((wt * om).sum() / wt.sum())
    se = math.sqrt(float((wt ** 2 * (om - rbar) ** 2).sum())) / wt.sum()
    m = len(ids)
    tb = []
    for _ in range(B):
        ii = [rng.randrange(m) for _ in range(m)]
        w, mm = wt[ii], om[ii]
        rb = float((w * mm).sum() / w.sum())
        seb = math.sqrt(float((w ** 2 * (mm - rb) ** 2).sum())) / w.sum()
        if seb > 0:
            tb.append((rb - rbar) / seb)
    tb = np.array(tb)
    thi, tlo = np.percentile(tb, 97.5), np.percentile(tb, 2.5)
    return rbar, rbar - thi * se, rbar - tlo * se


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=40)
    ap.add_argument("--k", type=int, default=50)
    ap.add_argument("--bins", type=int, default=10)
    args = ap.parse_args()

    lat, lon, y = load_footprints()
    tracks = load_tracks()
    assert len(tracks) == len(y), f"footprint/track 行数不一致 {len(y)} vs {len(tracks)}"
    mu, tf, crs = read_l4b()
    f_cell, _ = sample_cells(mu, tf, lat, lon)
    n = len(y)
    mu_ref = float(y.mean())

    valid = (f_cell > 0) & np.isfinite(f_cell)
    print(f"足迹 {n}，L4B 有值 {int(valid.sum())}（{valid.mean()*100:.1f}%）")
    print(f"L4B MU 足迹处均值 {f_cell[valid].mean():.1f} vs 足迹实测 {y.mean():.1f}")
    r2 = 1 - ((y[valid] - f_cell[valid]) ** 2).sum() / ((y[valid] - y[valid].mean()) ** 2).sum()
    print(f"L4B MU vs 足迹 agbd  R² = {r2:.3f}（对照 S2 单时相 4 波段 0.276）")

    # 全 AOI 有效格网（用于检测率诊断）
    mu_area = mu[(mu > 0) & (mu < 1e4)]
    print(f"全 AOI 有效 1km 格网 {mu_area.size}，均值 {mu_area.mean():.1f} Mg/ha")
    print(f"足迹均值/区域格网均值 = {y.mean()/mu_area.mean():.3f}")

    # ---- K=50 子抽样覆盖率检验（f 固定为 L4B，无需训练）----
    uniq = sorted(set(t for t in tracks if t != -1))
    rng = random.Random(SEED)
    cov0, wd0, est0 = [], [], []
    cov1, wd1, est1 = [], [], []
    edges = None
    for rep in range(args.reps):
        sub = rng.sample(uniq, args.k)
        sset = set(sub)
        si = np.array([i for i, t in enumerate(tracks) if t in sset and valid[i]])
        f = f_cell[si]
        r = y[si] - f
        mean_f = float(f.mean())
        resid = defaultdict(list)
        for i in si:
            resid[tracks[i]].append(float(y[i] - f_cell[i]))
        rbar, lo, hi = boot_t(resid, rng)
        cov0.append(mean_f + lo <= mu_ref <= mean_f + hi)
        wd0.append(hi - lo)
        est0.append(mean_f + rbar)

        # 检测概率校准：按 L4B MU 全区域分布 vs 足迹分布分箱
        if edges is None:
            edges = np.quantile(mu_area, np.linspace(0, 1, args.bins + 1))
            edges[0], edges[-1] = -1e9, 1e9
        ab = np.digitize(mu_area, edges[1:-1])
        fb = np.digitize(f_cell[si], edges[1:-1])
        P_all = np.array([(ab == k).sum() for k in range(args.bins)], float)
        P_all /= P_all.sum()
        P_s = np.array([(fb == k).sum() for k in range(args.bins)], float)
        P_s /= max(P_s.sum(), 1)
        w = np.array([P_all[fb[j]] / P_s[fb[j]] if P_s[fb[j]] > 0 else 1.0 for j in range(len(si))])
        w /= w.mean()
        # 轨道级权重 = 轨道内权重和；残差均值不变
        resid_w = defaultdict(list)
        for j, i in enumerate(si):
            resid_w[tracks[i]].append((float(y[i] - f_cell[i]), float(w[j])))
        # 加权残差均值（轨道内按权重平均）
        om = {o: sum(rr * ww for rr, ww in v) / sum(ww for _, ww in v) for o, v in resid_w.items()}
        wt = {o: sum(ww for _, ww in v) for o, v in resid_w.items()}
        # 加权点估计
        r1 = sum(om[o] * wt[o] for o in om) / sum(wt.values())
        rng2 = random.Random(SEED + rep)
        # 加权 bootstrap-t：对轨道重抽样，权重随轨道携带
        ids = sorted(om)
        m = len(ids)
        tb = []
        se = math.sqrt(sum(wt[o] ** 2 * (om[o] - r1) ** 2 for o in om)) / sum(wt.values())
        for _ in range(B):
            ii = [rng2.randrange(m) for _ in range(m)]
            ww = np.array([wt[ids[i]] for i in ii])
            mm = np.array([om[ids[i]] for i in ii])
            rb = float((ww * mm).sum() / ww.sum())
            seb = math.sqrt(float((ww ** 2 * (mm - rb) ** 2).sum())) / ww.sum()
            if seb > 0:
                tb.append((rb - r1) / seb)
        tb = np.array(tb)
        thi, tlo = np.percentile(tb, 97.5), np.percentile(tb, 2.5)
        lo1, hi1 = r1 - thi * se, r1 - tlo * se
        cov1.append(mean_f + lo1 <= mu_ref <= mean_f + hi1)
        wd1.append(hi1 - lo1)
        est1.append(mean_f + r1)
        if (rep + 1) % 10 == 0:
            print(f"  {rep+1}/{args.reps} 不校准 {np.mean(cov0)*100:.0f}% | "
                  f"校准 {np.mean(cov1)*100:.0f}%", flush=True)

    print(f"\n===== L4B 当密集预测 f（K={args.k}, R={args.reps}）=====")
    print(f"不校准：覆盖率 {np.mean(cov0)*100:.1f}%  半宽 ±{np.mean(wd0)/2/mu_ref*100:.1f}%  "
          f"偏倚 {np.mean(est0)-mu_ref:+.1f}")
    print(f"校准  ：覆盖率 {np.mean(cov1)*100:.1f}%  半宽 ±{np.mean(wd1)/2/mu_ref*100:.1f}%  "
          f"偏倚 {np.mean(est1)-mu_ref:+.1f}")
    print("对照（S2 f，同为名义95%）：±14.0%，覆盖率 85%（见 calibrate_holdout）")


if __name__ == "__main__":
    main()
