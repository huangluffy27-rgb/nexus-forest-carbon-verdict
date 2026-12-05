"""设计二的正确算法：不是"分层后取样本均值"，而是"用样地空间插值残差场"。

上一版 N 曲线的分层方差公式漏了层间协方差，结论（1500 块）不成立。
正确做法：μ̂ = 全区域 f 均值 + 残差场的区域均值；后者用普通克里金从样地插值，
方差由高斯过程积分公式给出（不再随 N 增大而触底）。

用法：python n_curve_krige.py
"""

import csv
import random
from pathlib import Path

import numpy as np
from pyproj import Transformer
from scipy.optimize import curve_fit
from sklearn.ensemble import RandomForestRegressor

HERE = Path(__file__).resolve().parent
LON0, LAT0, LON1, LAT1 = 100.0, 24.31, 101.0, 25.0
Z = 1.96
TARGET = 0.10
MU = 91.2
SEED = 20261205
K_FOLD = 5


def feat(X):
    b04, b08, b11, b12 = X[:, 0], X[:, 1], X[:, 2], X[:, 3]
    return np.column_stack([X,
                            (b08 - b04) / (b08 + b04 + 1e-6),
                            (b08 - b11) / (b08 + b11 + 1e-6),
                            (b08 - b12) / (b08 + b12 + 1e-6)])


def load():
    rows = list(csv.DictReader(open(HERE / "footprints_s2.csv", encoding="utf-8")))
    X = np.array([[float(r["B04"]), float(r["B08"]), float(r["B11"]), float(r["B12"])]
                  for r in rows])
    lat = np.array([float(r["lat"]) for r in rows])
    lon = np.array([float(r["lon"]) for r in rows])
    y = np.array([float(r["agbd"]) for r in rows])
    tr = []
    for r in csv.DictReader(open(HERE / "gedi_footprints_alltime.csv", encoding="utf-8")):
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


def variogram(r, x, y, n_pairs=3_000_000, max_km=50, bin_km=1.0):
    rng = np.random.default_rng(SEED)
    i = rng.integers(0, len(r), n_pairs)
    j = rng.integers(0, len(r), n_pairs)
    keep = i != j
    i, j = i[keep], j[keep]
    d = np.hypot(x[i] - x[j], y[i] - y[j]) / 1000.0
    sq = 0.5 * (r[i] - r[j]) ** 2
    nb = int(max_km / bin_km)
    bins = np.digitize(d, np.arange(1, nb + 1) * bin_km)
    hs, gs, ws = [], [], []
    for b in range(nb):
        m = bins == b
        if m.sum() > 200:
            hs.append((b + 0.5) * bin_km)
            gs.append(sq[m].mean())
            ws.append(m.sum())
    return np.array(hs), np.array(gs), np.array(ws)


def fit_vario(h, g, w):
    def model(x, c0, c1, a):
        return c0 + c1 * (1 - np.exp(-x / a))
    p, _ = curve_fit(model, h, g, p0=[g.min(), g.max() - g.min(), 10],
                     sigma=1 / np.sqrt(w), bounds=([0, 0, 0.5], [np.inf, np.inf, 200]),
                     maxfev=20000)
    return p


def fit_vario_constrained(h, g, w, sig2):
    """有效变异函数必须满足 c0+c1=样本方差；否则大 lag 会虚高。"""
    def model(x, c0, a):
        c1 = sig2 - c0
        return c0 + c1 * (1 - np.exp(-x / a))
    p, _ = curve_fit(model, h, g, p0=[min(g.max(), sig2 * 0.5), 15],
                     sigma=1 / np.sqrt(w), bounds=([0, 0.5], [sig2, 200]), maxfev=20000)
    return float(p[0]), float(sig2 - p[0]), float(p[1])


def fit_spherical(h, g, w, sig2):
    """球状模型：与经验变异函数（~25km 到基台）更吻合，且强制 c0+c1=方差。"""
    def model(x, c0, a):
        c1 = sig2 - c0
        t = np.minimum(x / a, 1.0)
        return c0 + c1 * (1.5 * t - 0.5 * t ** 3)
    p, _ = curve_fit(model, h, g, p0=[min(g.max(), sig2 * 0.5), 20],
                     sigma=1 / np.sqrt(w), bounds=([0, 1], [sig2, 200]), maxfev=20000)
    return float(p[0]), float(sig2 - p[0]), float(p[1])


def main():
    Xf, y, lat, lon, tracks = load()
    r = oof_residuals(Xf, y, tracks)
    sig2 = float(np.var(r))
    print(f"足迹 {len(y)}，残差 sd {np.sqrt(sig2):.1f}，方差 {sig2:.0f}")

    tr = Transformer.from_crs("EPSG:4326", "EPSG:32647", always_xy=True)
    x, yy = tr.transform(lon, lat)
    h, g, w = variogram(r, x, yy)
    c0f, c1f, af = fit_vario(h, g, w)
    print(f"无约束拟合：块金 {c0f:.0f}，偏基台 {c1f:.0f}，距离 {af:.1f} km"
          f"（c0+c1={c0f+c1f:.0f} vs 样本方差 {sig2:.0f}，>方差则无效）")
    c0e, c1e, ae = fit_vario_constrained(h, g, w, sig2)
    print(f"指数约束：块金 {c0e:.0f}，偏基台 {c1e:.0f}，距离 {ae:.1f} km")
    c0, c1, a = fit_spherical(h, g, w, sig2)
    print(f"球状拟合：块金 {c0:.0f}，偏基台 {c1:.0f}，变程 {a:.1f} km"
          f"（c0+c1={c0+c1:.0f}）")

    def cov(d):
        # 球状模型的协方差（h=0 时 c1，h≥a 时 0）
        t = np.minimum(d / a, 1.0)
        return c1 * (1 - 1.5 * t + 0.5 * t ** 3)

    # 面积域网格（约 1km）
    gx = np.linspace(LON0, LON1, 111)
    gy = np.linspace(LAT0, LAT1, 89)
    GX, GY = np.meshgrid(gx, gy)
    gxx, gyy = tr.transform(GX.ravel(), GY.ravel())
    G = np.column_stack([gxx, gyy])
    M = len(G)

    # 区域均值残差的总方差（连续域，块金对积分无贡献）
    rng = np.random.default_rng(SEED + 2)
    pa = np.column_stack([rng.uniform(LON0, LON1, 200_000), rng.uniform(LAT0, LAT1, 200_000)])
    pb = np.column_stack([rng.uniform(LON0, LON1, 200_000), rng.uniform(LAT0, LAT1, 200_000)])
    pax, pay = tr.transform(pa[:, 0], pa[:, 1])
    pbx, pby = tr.transform(pb[:, 0], pb[:, 1])
    dd = np.hypot(pax - pbx, pay - pby) / 1000.0
    C_dom = float(np.mean(cov(dd)))
    print(f"区域均值残差方差 = {C_dom:.1f}（sd {np.sqrt(C_dom):.1f}）")

    def krig_var(points_lonlat):
        px, py = tr.transform(points_lonlat[:, 0], points_lonlat[:, 1])
        n = len(px)
        dx = px[:, None] - px[None, :]
        dy = py[:, None] - py[None, :]
        D = np.hypot(dx, dy) / 1000.0
        K = cov(D)
        K[np.diag_indices(n)] += c0
        # 样点到全域格网的平均协方差
        dgx = px[:, None] - G[:, 0][None, :]
        dgy = py[:, None] - G[:, 1][None, :]
        DG = np.hypot(dgx, dgy) / 1000.0
        k = cov(DG).mean(axis=1)
        try:
            sol = np.linalg.solve(K, k)
        except np.linalg.LinAlgError:
            sol = np.linalg.lstsq(K, k, rcond=None)[0]
        v = C_dom - float(k @ sol)
        return max(v, 1e-9)

    print("\n  N   设计      残差域均值 sd   95% 半宽")
    designs = {}
    for n in (25, 50, 100, 150, 200, 300, 500, 800):
        for name in ("random", "grid"):
            vs = []
            reps = 5 if name == "random" else 1
            for rep in range(reps):
                rr = np.random.default_rng(SEED + 100 * n + rep)
                if name == "random":
                    pts = np.column_stack([rr.uniform(LON0, LON1, n),
                                           rr.uniform(LAT0, LAT1, n)])
                else:
                    side = int(np.ceil(np.sqrt(n)))
                    gxs = np.linspace(LON0 + 0.5 / side, LON1 - 0.5 / side, side)
                    gys = np.linspace(LAT0 + 0.5 / side, LAT1 - 0.5 / side, side)
                    XX, YY = np.meshgrid(gxs, gys)
                    pts = np.column_stack([XX.ravel()[:n], YY.ravel()[:n]])
                vs.append(krig_var(pts))
            v = float(np.mean(vs))
            hw = Z * np.sqrt(v) / MU
            designs.setdefault(name, []).append((n, hw))
            print(f"{n:4d}  {name:8s}  {np.sqrt(v):8.1f}      ±{hw*100:5.1f}%")

    for name in ("random", "grid"):
        hit = [n for n, hw in designs[name] if hw <= TARGET]
        print(f"\n{name} 布点：跨过 ±10% 所需 N ≈ {min(hit) if hit else '>800'}")

    print("\n注：克里金假设变异函数已知且平稳；实际变异函数有估计误差，"
          "且 f 的系统误差未计入。此表是设计下限，不是保证。")


if __name__ == "__main__":
    main()
