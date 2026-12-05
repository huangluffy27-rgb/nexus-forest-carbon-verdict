"""随机布点的极限：残差空间相关把有效样本锁死。

修正说明：早先"按 f 分层、取样本均值"的 1500 块结论有误——方差公式漏了层间
协方差，分层并不能降低区域均值的方差不低于 ρ̄σ² 的下限。本脚本只保留正确的
随机布点曲线；设计二的正确升级版（空间插值/克里金）见 n_curve_krige.py。

用法：python n_curve.py
"""

import csv
import random
from pathlib import Path

import numpy as np
from pyproj import Transformer
from sklearn.ensemble import RandomForestRegressor

from n_curve_krige import fit_spherical, variogram

HERE = Path(__file__).resolve().parent
CSV_S2 = HERE / "footprints_s2.csv"
CSV_GEDI = HERE / "gedi_footprints_alltime.csv"
LON0, LAT0, LON1, LAT1 = 100.0, 24.31, 101.0, 25.0
K_FOLD = 5
SEED = 20261205
Z = 1.96
TARGET = 0.10
MU = 91.2
SE_G = 0.131 / 1.44


def feat(X):
    b04, b08, b11, b12 = X[:, 0], X[:, 1], X[:, 2], X[:, 3]
    return np.column_stack([X,
                            (b08 - b04) / (b08 + b04 + 1e-6),
                            (b08 - b11) / (b08 + b11 + 1e-6),
                            (b08 - b12) / (b08 + b12 + 1e-6)])


def load():
    rows = list(csv.DictReader(open(CSV_S2, encoding="utf-8")))
    X = np.array([[float(r["B04"]), float(r["B08"]), float(r["B11"]), float(r["B12"])]
                  for r in rows])
    lat = np.array([float(r["lat"]) for r in rows])
    lon = np.array([float(r["lon"]) for r in rows])
    y = np.array([float(r["agbd"]) for r in rows])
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
    return feat(X), y, lat, lon, tr


def oof_residuals(Xf, y, tracks):
    uniq = sorted(set(t for t in tracks if t != -1))
    rng = random.Random(SEED)
    rng.shuffle(uniq)
    fold_of = {o: i % K_FOLD for i, o in enumerate(uniq)}
    trials = np.array([fold_of.get(t, -1) for t in tracks])
    pred = np.full(len(y), np.nan)
    for k in range(K_FOLD):
        te = trials == k
        rf = RandomForestRegressor(n_estimators=100, min_samples_leaf=5, n_jobs=-1,
                                   random_state=k)
        rf.fit(Xf[~te], y[~te])
        pred[te] = rf.predict(Xf[te])
    return y - pred


def main():
    Xf, y, lat, lon, tracks = load()
    r = oof_residuals(Xf, y, tracks)
    sig = float(np.std(r))
    sig2 = sig ** 2
    print(f"足迹 {len(y)}，OOF 残差 sd = {sig:.1f}（{sig/MU*100:.1f}% of μ）")

    tr = Transformer.from_crs("EPSG:4326", "EPSG:32647", always_xy=True)
    x, yy = tr.transform(lon, lat)
    h, g, w = variogram(r, x, yy)
    c0, c1, a = fit_spherical(h, g, w, sig2)
    print(f"球状变异函数：块金 {c0:.0f}，偏基台 {c1:.0f}，变程 {a:.1f} km")

    rng = np.random.default_rng(SEED + 1)
    px, py = rng.uniform(LON0, LON1, 200_000), rng.uniform(LAT0, LAT1, 200_000)
    qx, qy = rng.uniform(LON0, LON1, 200_000), rng.uniform(LAT0, LAT1, 200_000)
    pxx, pyy = tr.transform(px, py)
    qxx, qyy = tr.transform(qx, qy)
    d = np.hypot(pxx - qxx, pyy - qyy) / 1000.0
    t = np.minimum(d / a, 1.0)
    c_dom = float((c1 * (1 - 1.5 * t + 0.5 * t ** 3)).mean())
    rho_bar = c_dom / sig2
    print(f"区域均值残差方差 {c_dom:.1f}（sd {np.sqrt(c_dom):.1f}），ρ̄={rho_bar:.4f}")

    print("\n  N     有效样本   95%半宽(样地)   95%半宽(+GEDI)")
    for N in (10, 20, 50, 100, 200, 300, 500, 1000, 2000, 5000, 10000):
        deff = 1 + (N - 1) * rho_bar
        se_p = sig * np.sqrt(deff / N) / MU
        se_c = 1.0 / np.sqrt(1 / SE_G ** 2 + 1 / se_p ** 2)
        print(f"{N:6d}  {N/deff:7.1f}   ±{Z*se_p*100:6.1f}%        ±{Z*se_c*100:6.1f}%")

    print("\n随机布点：无论 N 多大都到不了 ±10%。")
    print("正确做法见 n_curve_krige.py：用样地空间插值残差场（克里金），约 300 块可达 ±10%。")


if __name__ == "__main__":
    main()
