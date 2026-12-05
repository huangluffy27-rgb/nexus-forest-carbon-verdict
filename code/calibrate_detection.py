"""检测概率 + 校准估计原型。

问题：GEDI 在密林/云下"打不到"，合格足迹偏向低生物量区（已知 −13% 偏倚）。
思路（跨学科：流行病学检测偏倚 / 天文学巡天选择函数）：
  1. 用全区域 Sentinel-2 预测 f 的分布当"总体"
  2. 比较足迹的 f 分布 vs 全区域 f 分布 → 得到各生物量区间的"相对检测率"
  3. 按 1/检测率 给足迹加权（逆概率加权 / 校准），让加权样本代表全区域
  4. K=50 子抽样覆盖率检验：不校准 vs 校准，看覆盖率能否从 85% 拉回 95%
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
from sklearn.ensemble import RandomForestRegressor

HERE = Path(__file__).resolve().parent
CSV_S2 = HERE / "footprints_s2.csv"
CSV_GEDI = HERE / "gedi_footprints_alltime.csv"
S2_DIR = Path("D:/S2_L2A")
SPECTRAL_ID = "S2B_MSIL2A_20210203T034949_R104_T47RPH_20210203T113928"
LON0, LAT0, LON1, LAT1 = 100.0, 24.31, 101.0, 25.0
K_FOLD = 5
B = 600
SEED = 20261205
TRANSFORMER = Transformer.from_crs("EPSG:4326", "EPSG:32647", always_xy=True)


def feat(X):
    b04, b08, b11, b12 = X[:, 0], X[:, 1], X[:, 2], X[:, 3]
    return np.column_stack([X,
                            (b08 - b04) / (b08 + b04 + 1e-6),
                            (b08 - b11) / (b08 + b11 + 1e-6),
                            (b08 - b12) / (b08 + b12 + 1e-6)])


def load_s2():
    rows = list(csv.DictReader(open(CSV_S2, encoding="utf-8")))
    X = np.array([[float(r["B04"]), float(r["B08"]), float(r["B11"]), float(r["B12"])]
                  for r in rows])
    y = np.array([float(r["agbd"]) for r in rows])
    return X, y


def load_tracks():
    tr = []
    for r in csv.DictReader(open(CSV_GEDI, encoding="utf-8")):
        if r["quality_flag"] != "1" or r["degrade_flag"] != "0":
            continue
        la, lo = float(r["lat"]), float(r["lon"])
        if not (LON0 <= lo <= LON1 and LAT0 <= la <= LAT1):
            continue
        o = -1
        for p in r["granule"].split("_"):
            if p.startswith("O") and p[1:].isdigit():
                o = int(p[1:])
                break
        tr.append(o)
    return tr


def full_aoi_f(model, grid_m=100):
    """全 AOI 100m 网格预测 f，返回全区域 f 分布。"""
    x0, y1 = TRANSFORMER.transform(LON0, LAT1)
    x1, y0 = TRANSFORMER.transform(LON1, LAT0)
    tw = max(1, int((x1 - x0) / grid_m))
    th = max(1, int((y1 - y0) / grid_m))
    grids = {}
    for b in ("B04", "B08", "B11", "B12"):
        p = next(S2_DIR.glob(f"*{SPECTRAL_ID}_{b}.tif"))
        with rasterio.open(p) as src:
            r0, c0 = src.index(x0, y1)
            r1, c1 = src.index(x1, y0)
            win = ((max(0, r0), min(src.height, r1)), (max(0, c0), min(src.width, c1)))
            grids[b] = src.read(1, window=win, out_shape=(th, tw))
    X = np.stack([grids[b].ravel() for b in ("B04", "B08", "B11", "B12")], axis=1).astype(float)
    valid = (X > 0).all(axis=1)
    X = X[valid]
    return model.predict(feat(X))


def boot_t(resid_by_track, rng):
    ids = sorted(resid_by_track)
    ns = np.array([len(resid_by_track[o]) for o in ids], dtype=float)
    om = np.array([np.mean(resid_by_track[o]) for o in ids])
    rbar = float((ns * om).sum() / ns.sum())
    se = math.sqrt(float((ns ** 2 * (om - rbar) ** 2).sum())) / ns.sum()
    m = len(ids)
    tb = []
    for _ in range(B):
        ii = [rng.randrange(m) for _ in range(m)]
        w, mm = ns[ii], om[ii]
        rb = float((w * mm).sum() / w.sum())
        seb = math.sqrt(float((w ** 2 * (mm - rb) ** 2).sum())) / w.sum()
        if seb > 0:
            tb.append((rb - rbar) / seb)
    tb = np.array(tb)
    thi, tlo = np.percentile(tb, 97.5), np.percentile(tb, 2.5)
    return rbar, rbar - thi * se, rbar - tlo * se


def boot_t_w(pair_by_track, rng):
    """加权版：每轨道 [(resid, w)]。"""
    ids = sorted(pair_by_track)
    om = np.array([sum(r * ww for r, ww in pair_by_track[o]) / sum(ww for _, ww in pair_by_track[o])
                   for o in ids])
    wt = np.array([sum(ww for _, ww in pair_by_track[o]) for o in ids])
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
    ap.add_argument("--k", type=int, default=50)
    ap.add_argument("--r", type=int, default=40)
    ap.add_argument("--bins", type=int, default=10)
    args = ap.parse_args()
    k_sub, reps, nbin = args.k, args.r, args.bins

    X, y = load_s2()
    tracks = load_tracks()
    n = len(y)
    Xf = feat(X)
    mu_ref = float(y.mean())
    uniq = sorted(set(t for t in tracks if t != -1))

    rf_all = RandomForestRegressor(n_estimators=100, min_samples_leaf=5, n_jobs=-1, random_state=0)
    rf_all.fit(Xf, y)
    f_fp = rf_all.predict(Xf)
    print("计算全 AOI f 分布 ...", flush=True)
    f_all = full_aoi_f(rf_all)
    print(f"全区域像元 {len(f_all)}，足迹 {n}，μ_ref={mu_ref:.1f}")

    # 检测率诊断 + 校准权重（按 f 分箱）
    edges = np.quantile(f_all, np.linspace(0, 1, nbin + 1))
    edges[0], edges[-1] = -1e9, 1e9
    ab = np.digitize(f_all, edges[1:-1])
    fb = np.digitize(f_fp, edges[1:-1])
    P_all = np.array([(ab == k).sum() for k in range(nbin)], float)
    P_all /= P_all.sum()
    P_s = np.array([(fb == k).sum() for k in range(nbin)], float)
    P_s /= P_s.sum()
    print("\n检测率诊断（按预测生物量 f 分箱，高 f = 密林）：")
    print("  箱  全区域  足迹   相对检测率")
    for k in range(nbin):
        rate = P_s[k] / P_all[k] if P_all[k] > 0 else 0
        print(f"  {k:2d}  {P_all[k]*100:5.1f}% {P_s[k]*100:5.1f}%   {rate:.2f}")
    w = np.array([P_all[fb[i]] / P_s[fb[i]] if P_s[fb[i]] > 0 else 1.0 for i in range(n)])
    w /= w.mean()

    rng = random.Random(SEED)
    cov0, cov1, wd0, wd1, b0, b1 = [], [], [], [], [], []
    for rep in range(reps):
        sub = rng.sample(uniq, k_sub)
        sub_set = set(sub)
        mask = np.array([t in sub_set for t in tracks])
        u = sub.copy()
        rng.shuffle(u)
        fold_of = {o: i % K_FOLD for i, o in enumerate(u)}
        trials = np.array([fold_of.get(t, -1) for t in tracks])
        oof_f = np.full(n, np.nan)
        for k in range(K_FOLD):
            te = mask & (trials == k)
            tr = mask & (trials != k)
            rf = RandomForestRegressor(n_estimators=80, min_samples_leaf=5,
                                       n_jobs=-1, random_state=rep * 10 + k)
            rf.fit(Xf[tr], y[tr])
            oof_f[te] = rf.predict(Xf[te])
        si = np.where(mask)[0]
        mean_f = float(oof_f[si].mean())

        rt = defaultdict(list)
        rt1 = defaultdict(list)
        for i in si:
            r = float(y[i] - oof_f[i])
            rt[tracks[i]].append(r)
            rt1[tracks[i]].append((r, float(w[i])))
        r0, lo0, hi0 = boot_t(rt, rng)
        cov0.append(mean_f + lo0 <= mu_ref <= mean_f + hi0)
        wd0.append(hi0 - lo0)
        b0.append(mean_f + r0)
        r1, lo1, hi1 = boot_t_w(rt1, rng)
        cov1.append(mean_f + lo1 <= mu_ref <= mean_f + hi1)
        wd1.append(hi1 - lo1)
        b1.append(mean_f + r1)
        if (rep + 1) % 10 == 0:
            print(f"  {rep+1}/{reps} 不校准 {np.mean(cov0)*100:.0f}% | "
                  f"校准 {np.mean(cov1)*100:.0f}%", flush=True)

    print(f"\n===== 检测概率校准结果（K={k_sub}, {nbin} 箱）=====")
    print(f"不校准 PPI：覆盖率 {np.mean(cov0)*100:.1f}%  半宽 ±{np.mean(wd0)/2/mu_ref*100:.1f}%  偏倚 {np.mean(b0)-mu_ref:+.1f}")
    print(f"校准   PPI：覆盖率 {np.mean(cov1)*100:.1f}%  半宽 ±{np.mean(wd1)/2/mu_ref*100:.1f}%  偏倚 {np.mean(b1)-mu_ref:+.1f}")


if __name__ == "__main__":
    main()
