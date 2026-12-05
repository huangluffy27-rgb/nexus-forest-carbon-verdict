"""新数据源 S1 增量试验：S2 光学 vs S2 + Sentinel-1 雷达。

S1 C 波段后向散射与 GEDI 足迹相互独立（不同传感器、不同物理量），
若能降低残差方差，真实 95% 区间就会从 ±12.7% 收窄。

用法：python analyze_s1.py [--reps 40]
"""

import argparse
import csv
import math
import random
from collections import defaultdict
from pathlib import Path

import numpy as np
from sklearn.ensemble import RandomForestRegressor

HERE = Path(__file__).resolve().parent
CSV_S2 = HERE / "footprints_s2.csv"
CSV_GEDI = HERE / "gedi_footprints_alltime.csv"
S1 = HERE / "s1_cache.npz"
LON0, LAT0, LON1, LAT1 = 100.0, 24.31, 101.0, 25.0
K_FOLD = 5
B = 1200
SEED = 20261205


def feat_s2(X):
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


def s1_features():
    d = np.load(S1)
    n = len(d["vv_asc_2021-02-01"])
    vv = np.zeros(n)
    vh = np.zeros(n)
    for pol, out in (("vv", vv), ("vh", vh)):
        arrs = [d[k] for k in d.files if k.startswith(pol + "_")]
        M = np.vstack(arrs)                      # 日期/轨道 x 足迹
        with np.errstate(invalid="ignore"):
            db = 10 * np.log10(np.clip(M, 1e-6, None))
        out[:] = np.nanmean(db, axis=0)
    ratio = vh - vv
    # 缺失填中位数 + 缺失指示
    miss = ~np.isfinite(vv)
    for a in (vv, vh, ratio):
        a[~np.isfinite(a)] = np.nanmedian(a)
    return np.column_stack([vv, vh, ratio, miss.astype(float)])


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


def cv_r2(X, y, tracks, seed=0):
    """轨道分组 5 折交叉验证 R²。"""
    uniq = sorted(set(t for t in tracks if t != -1))
    rng = random.Random(seed)
    rng.shuffle(uniq)
    fold_of = {o: i % K_FOLD for i, o in enumerate(uniq)}
    trials = np.array([fold_of.get(t, -1) for t in tracks])
    pred = np.full(len(y), np.nan)
    for k in range(K_FOLD):
        te = trials == k
        rf = RandomForestRegressor(n_estimators=60, min_samples_leaf=5, n_jobs=-1,
                                   random_state=seed * 10 + k)
        rf.fit(X[~te], y[~te])
        pred[te] = rf.predict(X[te])
    return 1 - ((y - pred) ** 2).sum() / ((y - y.mean()) ** 2).sum()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=40)
    ap.add_argument("--k", type=int, default=50)
    args = ap.parse_args()

    Xs, y = load_s2()
    tracks = load_tracks()
    assert len(tracks) == len(y)
    Fs = feat_s2(Xs)
    F1 = np.column_stack([Fs, s1_features()])
    mu_ref = float(y.mean())
    uniq = sorted(set(t for t in tracks if t != -1))
    print(f"足迹 {len(y)}，轨道 {len(uniq)}，μ_ref={mu_ref:.1f}")

    print(f"S2 交叉验证 R² = {cv_r2(Fs, y, tracks):.3f}")
    print(f"S2+S1 交叉验证 R² = {cv_r2(F1, y, tracks):.3f}")

    rng = random.Random(SEED)
    res = {"s2": ([], [], []), "s2s1": ([], [], [])}
    for rep in range(args.reps):
        sub = rng.sample(uniq, args.k)
        sset = set(sub)
        mask = np.array([t in sset for t in tracks])
        u = sub.copy()
        rng.shuffle(u)
        fold_of = {o: i % K_FOLD for i, o in enumerate(u)}
        trials = np.array([fold_of.get(t, -1) for t in tracks])
        for name, X in (("s2", Fs), ("s2s1", F1)):
            oof = np.full(len(y), np.nan)
            for k in range(K_FOLD):
                te = mask & (trials == k)
                tr = mask & (trials != k)
                rf = RandomForestRegressor(n_estimators=80, min_samples_leaf=5, n_jobs=-1,
                                           random_state=rep * 10 + k)
                rf.fit(X[tr], y[tr])
                oof[te] = rf.predict(X[te])
            si = np.where(mask)[0]
            mean_f = float(oof[si].mean())
            resid = defaultdict(list)
            for i in si:
                resid[tracks[i]].append(float(y[i] - oof[i]))
            rbar, lo, hi = boot_t(resid, rng)
            cov, wd, est = res[name]
            cov.append(mean_f + lo <= mu_ref <= mean_f + hi)
            wd.append(hi - lo)
            est.append(mean_f + rbar)
        if (rep + 1) % 10 == 0:
            print(f"  {rep+1}/{args.reps}  S2 {np.mean(res['s2'][0])*100:.0f}% / "
                  f"S2+S1 {np.mean(res['s2s1'][0])*100:.0f}%", flush=True)

    print(f"\n===== K={args.k} 子抽样独立覆盖率（R={args.reps}）=====")
    for name, label in (("s2", "S2 光学"), ("s2s1", "S2 + S1 雷达")):
        cov, wd, est = res[name]
        print(f"{label:12s} 覆盖率 {np.mean(cov)*100:.1f}%  "
              f"半宽 ±{np.mean(wd)/2/mu_ref*100:.1f}%  偏倚 {np.mean(est)-mu_ref:+.1f}")
    print("\n（名义 90% 区间；换算真实 95% 需 ×1.96/1.645）")


if __name__ == "__main__":
    main()
