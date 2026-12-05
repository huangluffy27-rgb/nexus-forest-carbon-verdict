"""把 PPI 区间覆盖率从 92.5% 校准到接近 95%（Cluster-Robust 校准）。

在同一个覆盖率检验框架里，对比三种区间构造法（都用轨道=簇）：
  A. bootstrap 分位法      —— 目前用的，覆盖 92.5%（欠覆盖）
  B. 轨道等权 se + t(m-1)  —— cluster-robust 的 naive t 区间
  C. bootstrap-t（学生化） —— 每簇重采样后算 t 统计量的分位

看哪种把覆盖率拉回 ~95%，且区间不至于过宽。
"""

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
M_CAL = 31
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


def t_crit_975(nu):
    """Cornish-Fisher 近似 t 分布 0.975 分位（无需 scipy）。"""
    z = 1.959964
    return z + (z ** 3 + z) / (4 * nu) + (5 * z ** 5 + 16 * z ** 3 + 3 * z) / (96 * nu ** 2)


def main():
    X, y = load_s2()
    tracks = load_tracks()
    Xf = feat(X)
    mu_ref = y.mean()
    uniq = sorted(set(t for t in tracks if t != -1))
    print(f"覆盖率校准：足迹 {len(y)}，轨道 {len(uniq)}，每次抽 {M_CAL} 校准，R={R}")

    rng = random.Random(SEED)
    B = 2000
    res = {k: {"cov": [], "w": []} for k in ("A_boot", "B_t", "C_boott")}

    for rep in range(R):
        u = uniq.copy()
        rng.shuffle(u)
        cal = set(u[:M_CAL])
        tr = np.array([t not in cal for t in tracks])
        cm = ~tr
        rf = RandomForestRegressor(n_estimators=100, min_samples_leaf=5,
                                   n_jobs=-1, random_state=rep)
        rf.fit(Xf[tr], y[tr])
        f_all = rf.predict(Xf)
        mean_f = float(f_all.mean())

        bt = defaultdict(list)
        for idx in np.where(cm)[0]:
            bt[tracks[idx]].append(float(y[idx] - f_all[idx]))
        ids = sorted(bt)
        tmeans = np.array([np.mean(bt[o]) for o in ids])
        m = len(ids)
        rbar = tmeans.mean()
        se = tmeans.std(ddof=1) / math.sqrt(m)

        # A: bootstrap 分位（轨道等权）
        bud = np.array([tmeans[[rng.randrange(m) for _ in range(m)]].mean() for _ in range(B)])
        loA, hiA = mean_f + np.percentile(bud, 2.5), mean_f + np.percentile(bud, 97.5)

        # B: t(m-1) 分位
        tc = t_crit_975(m - 1)
        loB, hiB = mean_f + rbar - tc * se, mean_f + rbar + tc * se

        # C: bootstrap-t
        tb = []
        for _ in range(B):
            bm = tmeans[[rng.randrange(m) for _ in range(m)]]
            seb = bm.std(ddof=1) / math.sqrt(m)
            if seb > 0:
                tb.append((bm.mean() - rbar) / seb)
        tb = np.array(tb)
        thi, tlo = np.percentile(tb, 97.5), np.percentile(tb, 2.5)
        loC, hiC = mean_f + rbar - thi * se, mean_f + rbar - tlo * se

        for k, (lo, hi) in (("A_boot", (loA, hiA)), ("B_t", (loB, hiB)), ("C_boott", (loC, hiC))):
            res[k]["cov"].append(lo <= mu_ref <= hi)
            res[k]["w"].append(hi - lo)

        if (rep + 1) % 10 == 0:
            print(f"  {rep+1}/{R}", flush=True)

    print("\n===== 校准结果（名义 95%）=====")
    print(f"{'方法':<12}{'覆盖率':>10}{'区间半宽':>14}")
    label = {"A_boot": "A bootstrap分位", "B_t": "B t(m-1)", "C_boott": "C bootstrap-t"}
    for k in ("A_boot", "B_t", "C_boott"):
        cov = np.mean(res[k]["cov"]) * 100
        hw = np.mean(res[k]["w"]) / 2 / mu_ref * 100
        flag = "  <= 最优" if abs(cov - 95) < 1.5 else ""
        print(f"{label[k]:<12}{cov:>9.1f}%{hw:>12.1f}%{flag}")


if __name__ == "__main__":
    main()
