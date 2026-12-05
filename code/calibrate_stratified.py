"""分层加权 PPI：按纬度分层，层内残差校正 + 层间加权，检验覆盖率能否从 85% 拉回 95%。

问题回顾：K=50 子抽样时，普通 PPI 覆盖率只有 85%（空间抽样偏差 bootstrap 补不上）。
假设：按纬度分层后，每层内空间更同质，"层间差异"被算进 mean_f，层内残差校正
      重新估方差，抽样偏差被限制在层内，覆盖率上升。

做法：全局交叉拟合拿 out-of-fold 残差；按纬度分 S 层；全区 = Σ(层足迹占比·层PPI)；
      每层独立 bootstrap 轨道后加权求和，得全区分布。
"""

import argparse
import csv
import random
from collections import defaultdict
from pathlib import Path

import numpy as np
from sklearn.ensemble import RandomForestRegressor

HERE = Path(__file__).resolve().parent
CSV_S2 = HERE / "footprints_s2.csv"
CSV_GEDI = HERE / "gedi_footprints_alltime.csv"
LON0, LAT0, LON1, LAT1 = 100.0, 24.31, 101.0, 25.0
K_FOLD = 5
SEED = 20261205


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
    lat = np.array([float(r["lat"]) for r in rows])
    return X, y, lat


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


def strat_boot(oof_f, oof_resid, tracks, lat, mask, S, rng, B=600):
    edges = np.linspace(LAT0, LAT1, S + 1)
    sz = np.digitize(lat, edges[1:-1])
    layers = []
    for s in range(S):
        idx = np.where(mask & (sz == s))[0]
        if len(idx) < 10:
            continue
        mf = float(oof_f[idx].mean())
        rt = defaultdict(list)
        for i in idx:
            rt[tracks[i]].append(float(oof_resid[i]))
        layers.append((len(idx), mf, rt))
    if not layers:
        return None
    N = sum(l[0] for l in layers)

    def ppi_layer(l, resample):
        n_s, mf, rt = l
        if not resample:
            num = sum(len(v) * np.mean(v) for v in rt.values())
            den = sum(len(v) for v in rt.values())
            return mf + num / den
        ids = list(rt)
        ii = [rng.choice(ids) for _ in range(len(ids))]
        num = sum(len(rt[o]) * np.mean(rt[o]) for o in ii)
        den = sum(len(rt[o]) for o in ii)
        return mf + num / den

    est = sum((l[0] / N) * ppi_layer(l, False) for l in layers)
    boots = [sum((l[0] / N) * ppi_layer(l, True) for l in layers) for _ in range(B)]
    lo, hi = np.percentile(boots, [2.5, 97.5])
    return est, lo, hi


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--k", type=int, default=50)
    ap.add_argument("--r", type=int, default=40)
    ap.add_argument("--s", type=int, default=5)
    args = ap.parse_args()
    k_sub, reps, S = args.k, args.r, args.s

    X, y, lat = load_s2()
    tracks = load_tracks()
    Xf = feat(X)
    n = len(y)
    mu_ref = float(y.mean())
    uniq = sorted(set(t for t in tracks if t != -1))
    print(f"分层加权 PPI：{len(uniq)} 轨道，抽 K={k_sub}，S={S} 纬度层，R={reps}")
    print(f"μ_ref（全量足迹均值）={mu_ref:.1f} Mg/ha\n")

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
        oof_resid = y - oof_f

        res = strat_boot(oof_f, oof_resid, tracks, lat, mask, S, rng)
        if res is None:
            continue
        est, lo, hi = res
        covs.append(lo <= mu_ref <= hi)
        widths.append(hi - lo)
        ests.append(est)
        if (rep + 1) % 10 == 0:
            print(f"  {rep+1}/{reps} 覆盖 {np.mean(covs)*100:.0f}%  "
                  f"半宽 ±{np.mean(widths)/2/mu_ref*100:.1f}%", flush=True)

    print(f"\n===== 分层 PPI 结果（K={k_sub}, S={S}）=====")
    print(f"95% 覆盖率   {np.mean(covs)*100:.1f}%（名义 95%）")
    print(f"平均半宽     ±{np.mean(widths)/2/mu_ref*100:.1f}%")
    print(f"点估计偏倚   {np.mean(ests)-mu_ref:+.1f} Mg/ha")
    print(f"对照：不分层 85.0% / ±14.0%")


if __name__ == "__main__":
    main()
