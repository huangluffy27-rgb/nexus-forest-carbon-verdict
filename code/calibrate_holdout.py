"""严格独立覆盖率验证：子抽样制造真正的抽样随机性。

之前交叉拟合用满全部 101 轨道，点估计=全量均值，"覆盖率 100%"是事后循环，不能当证据。
这里改成：每次从 101 条轨道里随机抽 K 条（模拟"这个项目只有 K 条轨道"），
在 K 条内做 5 折交叉拟合 + bootstrap-t 算区间，检验它能否覆盖"全量足迹均值" mu_ref。

因为有"抽哪 K 条"的随机性，覆盖率是真正的频率检验，不再是循环。
K=50（约半数轨道）；也可传 --k 测其他档位。预期：覆盖率 ≈95% 才说明区间可信。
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
LON0, LAT0, LON1, LAT1 = 100.0, 24.31, 101.0, 25.0

R = 40
K_FOLD = 5
B = 1500
SEED = 20261205


def feat(X):
    b04, b08, b11, b12 = X[:, 0], X[:, 1], X[:, 2], X[:, 3]
    return np.column_stack([
        X,
        (b08 - b04) / (b08 + b04 + 1e-6),
        (b08 - b11) / (b08 + b11 + 1e-6),
        (b08 - b12) / (b08 + b12 + 1e-6),
    ])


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


def boot_t(resid_by_track, rng):
    """轨道聚类、足迹加权的 bootstrap-t 区间（围绕权重均值）。"""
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--k", type=int, default=50)
    ap.add_argument("--r", type=int, default=R)
    args = ap.parse_args()
    k_sub, reps = args.k, args.r

    X, y = load_s2()
    tracks = load_tracks()
    Xf = feat(X)
    n = len(y)
    mu_ref = float(y.mean())
    uniq = sorted(set(t for t in tracks if t != -1))
    print(f"子抽样独立覆盖率验证：全量 {len(uniq)} 轨道，每次抽 K={k_sub}，R={reps}")
    print(f"μ_ref（全量足迹均值）= {mu_ref:.1f} Mg/ha（≈区域真值代理）\n")

    rng = random.Random(SEED)
    covs, widths, ests = [], [], []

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
        resid = defaultdict(list)
        for idx in si:
            resid[tracks[idx]].append(float(y[idx] - oof_f[idx]))
        rbar, rlo, rhi = boot_t(resid, rng)
        lo, hi = mean_f + rlo, mean_f + rhi

        covs.append(lo <= mu_ref <= hi)
        widths.append(hi - lo)
        ests.append(mean_f + rbar)
        if (rep + 1) % 10 == 0:
            print(f"  {rep+1}/{reps}  当前覆盖率 {np.mean(covs)*100:.0f}%  "
                  f"半宽 ±{np.mean(widths)/2/mu_ref*100:.1f}%", flush=True)

    print(f"\n===== K={k_sub} 子抽样独立覆盖率结果 =====")
    print(f"95% 区间覆盖率   {np.mean(covs)*100:.1f}%（名义 95%）")
    print(f"平均区间半宽     ±{np.mean(widths)/2:.1f} Mg/ha（±{np.mean(widths)/2/mu_ref*100:.1f}%）")
    print(f"点估计偏倚       {np.mean(ests)-mu_ref:+.1f} Mg/ha")
    print(f"\n对照：全量 101 轨道交叉拟合 ±7.7%（循环覆盖 100%）；"
          f"31 校准 + 分位 ±15%（覆盖 92.5%）")


if __name__ == "__main__":
    main()
