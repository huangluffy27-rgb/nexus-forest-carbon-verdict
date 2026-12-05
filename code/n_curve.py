"""N 曲线：需要多少块独立样地，才能把真实 95% 区间压到 ±10%？

口径：
  - 目标量 μ = 全量足迹均值（91.2 Mg/ha，沿用前几份文档的代理真值）
  - 样地独立、在 AOI 内均匀随机布设，用 PPI 校正密集预测 f（S2 随机森林）
  - 样地校正的方差 = σ²·deff(N)/N，其中 deff 由残差空间自相关（变异函数）估计
  - 保守起见，另给一条"与现有 GEDI 轨道联合"的曲线（GEDI 侧 SE 用 K=50 的诚实值）

用法：python n_curve.py
"""

import csv
import random
from pathlib import Path

import numpy as np
from pyproj import Transformer
from scipy.optimize import curve_fit
from sklearn.ensemble import RandomForestRegressor

HERE = Path(__file__).resolve().parent
CSV_S2 = HERE / "footprints_s2.csv"
CSV_GEDI = HERE / "gedi_footprints_alltime.csv"
LON0, LAT0, LON1, LAT1 = 100.0, 24.31, 101.0, 25.0
K_FOLD = 5
SEED = 20261205
Z = 1.96
TARGET = 0.10
MU = 91.2
# K=50 诚实检验：名义95%半宽 13.1%，实际覆盖率 85% → 真实 SE ≈ 13.1/1.44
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
    hs, gs, cnt = [], [], []
    for b in range(nb):
        m = bins == b
        if m.sum() > 200:
            hs.append((b + 0.5) * bin_km)
            gs.append(sq[m].mean())
            cnt.append(m.sum())
    return np.array(hs), np.array(gs), np.array(cnt)


def fit_vario(h, g, w):
    def model(x, c0, c1, a):
        return c0 + c1 * (1 - np.exp(-x / a))
    p0 = [max(g.min(), 1), max(g.max() - g.min(), 1), 10]
    bounds = ([0, 0, 0.5], [np.inf, np.inf, 200])
    p, _ = curve_fit(model, h, g, p0=p0, sigma=1 / np.sqrt(w), bounds=bounds, maxfev=20000)
    return p


def main():
    Xf, y, lat, lon, tracks = load()
    r = oof_residuals(Xf, y, tracks)
    sig = float(np.std(r))
    print(f"足迹 {len(y)}，OOF 残差 sd = {sig:.1f} Mg/ha（{sig/MU*100:.1f}% of μ）")

    tr = Transformer.from_crs("EPSG:4326", "EPSG:32647", always_xy=True)
    x, yy = tr.transform(lon, lat)
    h, g, w = variogram(r, x, yy)
    c0, c1, a = fit_vario(h, g, w)
    print(f"变异函数拟合：块金 {c0:.0f}，基台增量 {c1:.0f}，相关距离 {a:.1f} km"
          f"（总方差 {sig**2:.0f}）")

    # 随机点对的距离分布 → 平均空间相关系数
    rng = np.random.default_rng(SEED + 1)
    px = rng.uniform(LON0, LON1, 200_000)
    py = rng.uniform(LAT0, LAT1, 200_000)
    qx = rng.uniform(LON0, LON1, 200_000)
    qy = rng.uniform(LAT0, LAT1, 200_000)
    pxx, pyy = tr.transform(px, py)
    qxx, qyy = tr.transform(qx, qy)
    d = np.hypot(pxx - qxx, pyy - qyy) / 1000.0
    gam = c0 + c1 * (1 - np.exp(-d / a))
    rho = np.clip(1 - gam / sig ** 2, 0, 1)
    rho_bar = float(rho.mean())
    print(f"随机点对平均相关系数 ρ̄ = {rho_bar:.4f} → 有效样本上限 ≈ {1/rho_bar:.0f}")

    print("\n  N      deff     SE_样地   95%半宽(样地)  95%半宽(+GEDI)")
    rows = []
    for N in (10, 20, 50, 100, 200, 300, 500, 800, 1000, 1500, 2000, 3000, 5000, 10000):
        deff = 1 + (N - 1) * rho_bar
        se_p = sig * np.sqrt(deff / N) / MU
        hw_p = Z * se_p
        se_c = 1.0 / np.sqrt(1 / SE_G ** 2 + 1 / se_p ** 2)
        hw_c = Z * se_c
        rows.append((N, deff, se_p, hw_p, hw_c))
        print(f"{N:6d}  {deff:7.1f}  {se_p*100:6.2f}%   ±{hw_p*100:6.1f}%        ±{hw_c*100:6.1f}%")

    for name, idx in (("样地单独", 3), ("样地+GEDI", 4)):
        hit = [N for (N, _, _, hwp, hwc), v in zip(rows, [x[idx] for x in rows])
               if v <= TARGET]
        print(f"\n{name}：跨过 ±10% 所需 N = "
              f"{min(hit) if hit else '>10000（做不到）'}")

    # ---- 分层抽样：按全区域 f 十分位分层、按面积比例分配 ----
    # 注意：分层边界必须来自全区域 f 分布（面积口径），不是足迹分布
    print("\n===== 按预测 f 十分位分层抽样（面积口径，比例分配）=====")
    import pickle

    import calibrate_detection as cd
    model = pickle.load(open(HERE / "s2_agb_model.pkl", "rb"))
    f_all = cd.full_aoi_f(model)
    edges = np.quantile(f_all, np.linspace(0, 1, 11))
    edges[0], edges[-1] = -1e9, 1e9
    ab = np.digitize(f_all, edges[1:-1])
    w_h = np.array([(ab == k).mean() for k in range(10)])
    f_oof = y - r
    hstr = np.digitize(f_oof, edges[1:-1])
    s_h = np.array([float(np.std(r[hstr == k])) for k in range(10)])
    sig_w = float(np.sqrt((w_h * s_h ** 2).sum()))
    print("  层  权重   层内残差 sd")
    for k in range(10):
        print(f"  {k:2d}  {w_h[k]*100:4.1f}%   {s_h[k]:5.1f}")
    print(f"层内合并 sd = {sig_w:.1f}（全局 {sig:.1f}），"
          f"iid 所需 N = {(Z*sig_w/(TARGET*MU))**2:.0f}")

    print("\n  N     95%半宽(分层)   95%半宽(+GEDI)")
    rows2 = []
    for N in (10, 20, 50, 100, 200, 300, 500, 800, 1000, 1500, 2000, 3000, 5000, 10000):
        # Var = (1/N)·Σ w_h s_h² [1+(N w_h -1)ρ̄]
        var = sum(w_h[k] * s_h[k] ** 2 * (1 + (N * w_h[k] - 1) * rho_bar)
                  for k in range(10)) / N
        se_p = float(np.sqrt(var)) / MU
        hw_p = Z * se_p
        se_c = 1.0 / np.sqrt(1 / SE_G ** 2 + 1 / se_p ** 2)
        rows2.append((N, hw_p, Z * se_c))
        print(f"{N:6d}   ±{hw_p*100:6.1f}%        ±{Z*se_c*100:6.1f}%")
    for name, idx in (("分层样地单独", 1), ("分层样地+GEDI", 2)):
        hit = [x[0] for x in rows2 if x[idx] <= TARGET]
        print(f"{name}：跨过 ±10% 所需 N = {min(hit) if hit else '>10000（做不到）'}")

    print("\n注：ρ̄ 由残差变异函数与均匀随机点对估计；若残差空间相关更强，"
          "所需 N 更大。场测量误差（约 10–20%）尚未计入。")


if __name__ == "__main__":
    main()
