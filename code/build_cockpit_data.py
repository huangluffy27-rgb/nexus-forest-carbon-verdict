"""构建"证据驾驶舱"数据：1km 生物量图 + 变异函数 + 空间均衡布点 + 区间曲线。

输出 cockpit_data.json，供 build_cockpit.py 生成自包含 HTML。
"""

import json
import pickle
from pathlib import Path

import numpy as np
import rasterio
from pyproj import Transformer
from scipy.spatial import cKDTree

import calibrate_detection as cd
from n_curve import load, oof_residuals, variogram, MU
from n_curve_krige import fit_spherical

HERE = Path(__file__).resolve().parent
LON0, LAT0, LON1, LAT1 = 100.0, 24.31, 101.0, 25.0
N_POINTS = 400
GRID_M = 1000

TR = Transformer.from_crs("EPSG:4326", "EPSG:32647", always_xy=True)
INV = Transformer.from_crs("EPSG:32647", "EPSG:4326", always_xy=True)


def build_grid(model):
    x0, y1 = TR.transform(LON0, LAT1)
    x1, y0 = TR.transform(LON1, LAT0)
    tw = int((x1 - x0) / GRID_M)
    th = int((y1 - y0) / GRID_M)
    bands = {}
    for b in ("B04", "B08", "B11", "B12"):
        p = next(cd.S2_DIR.glob(f"*{cd.SPECTRAL_ID}_{b}.tif"))
        with rasterio.open(p) as src:
            r0, c0 = src.index(x0, y1)
            r1, c1 = src.index(x1, y0)
            win = ((max(0, r0), min(src.height, r1)), (max(0, c0), min(src.width, c1)))
            bands[b] = src.read(1, window=win, out_shape=(th, tw))
    X = np.stack([bands[b].ravel() for b in ("B04", "B08", "B11", "B12")], axis=1).astype(float)
    valid = (X > 0).all(axis=1)
    pred = np.full(len(X), np.nan)
    if valid.any():
        pred[valid] = model.predict(cd.feat(X[valid]))
    grid = pred.reshape(th, tw)
    xs = x0 + (np.arange(tw) + 0.5) * (x1 - x0) / tw
    ys = y1 - (np.arange(th) + 0.5) * (y1 - y0) / th
    XX, YY = np.meshgrid(xs, ys)
    return grid, XX, YY


def main():
    Xf, y, lat, lon, tracks = load()
    r = oof_residuals(Xf, y, tracks)
    sig2 = float(np.var(r))
    fx, fy = TR.transform(lon, lat)
    h, g, w = variogram(r, fx, fy)
    c0, c1, a = fit_spherical(h, g, w, sig2)
    print(f"残差 sd {np.sqrt(sig2):.1f}；球状模型 c0={c0:.0f} c1={c1:.0f} a={a:.1f}km")

    model = pickle.load(open(HERE / "s2_agb_model.pkl", "rb"))
    grid, XX, YY = build_grid(model)
    ok = np.isfinite(grid)
    print(f"1km 网格 {grid.shape}，有效 {int(ok.sum())}")

    def cov(d):
        t = np.minimum(d / a, 1.0)
        return c1 * (1 - 1.5 * t + 0.5 * t ** 3)

    # 区域均值残差方差（随机点对）
    rng = np.random.default_rng(20261205)
    p = TR.transform(rng.uniform(LON0, LON1, 200_000), rng.uniform(LAT0, LAT1, 200_000))
    q = TR.transform(rng.uniform(LON0, LON1, 200_000), rng.uniform(LAT0, LAT1, 200_000))
    dd = np.hypot(p[0] - q[0], p[1] - q[1]) / 1000.0
    c_dom = float(cov(dd).mean())
    print(f"区域均值残差方差 {c_dom:.1f}（sd {np.sqrt(c_dom):.1f}）")

    # 空间均衡布点：先离现有足迹最远处，再 farthest-point
    cand = np.column_stack([XX[ok], YY[ok]])
    tree = cKDTree(np.column_stack([fx, fy]))
    d0, _ = tree.query(cand)
    first = int(np.argmax(d0))
    order = [first]
    dmin = np.hypot(cand[:, 0] - cand[first, 0], cand[:, 1] - cand[first, 1])
    for _ in range(1, N_POINTS):
        i = int(np.argmax(dmin))
        order.append(i)
        dmin = np.minimum(dmin, np.hypot(cand[:, 0] - cand[i, 0], cand[:, 1] - cand[i, 1]))
    order = np.array(order)
    pts = cand[order]
    plon, plat = INV.transform(pts[:, 0], pts[:, 1])
    print(f"布点 {len(pts)} 个，首点离最近足迹 {d0[first]/1000:.1f} km")

    # 区间曲线：样地单独 + 叠加 GEDI（SE_G 由 K=50 覆盖率 85% 反推）
    SE_G = 0.131 / 1.44
    dom = np.column_stack([XX[ok], YY[ok]])
    checkpoints = list(range(0, N_POINTS + 1, 25))
    curve = []
    for n in checkpoints:
        if n == 0:
            var = c_dom
        else:
            s = pts[:n]
            D = np.hypot(s[:, None, 0] - s[None, :, 0], s[:, None, 1] - s[None, :, 1]) / 1000.0
            K = cov(D) + c0 * np.eye(n)
            DG = np.hypot(s[:, None, 0] - dom[None, :, 0], s[:, None, 1] - dom[None, :, 1]) / 1000.0
            k = cov(DG).mean(axis=1)
            var = c_dom - float(k @ np.linalg.solve(K, k))
        var = max(var, 1e-6)
        hw_p = 1.96 * np.sqrt(var) / MU
        if n == 0:
            # 没有新样地时，"叠加 GEDI"就是现有 GEDI 区间本身，不能与先验做逆方差
            hw_c = 0.178
        else:
            se_p = hw_p / 1.96
            se_c = 1.0 / np.sqrt(1 / SE_G ** 2 + 1 / se_p ** 2)
            hw_c = 1.96 * se_c
        curve.append([n, round(float(hw_p), 4), round(float(hw_c), 4)])
        if n % 100 == 0:
            print(f"  N={n}: 样地 ±{hw_p*100:.1f}% | +GEDI ±{hw_c*100:.1f}%", flush=True)

    data = {
        "meta": {
            "lon0": LON0,
            "lon1": LON1, "lat0": LAT0, "lat1": LAT1,
            "nx": int(grid.shape[1]), "ny": int(grid.shape[0]),
            "mu": MU, "c0": round(c0, 1), "c1": round(c1, 1), "range_km": round(a, 1),
            "gedi_hw": 0.178, "gedi_hw_cal": 0.127,
            "n_total": N_POINTS, "cost_per_plot": 750,
        },
        "values": [None if not np.isfinite(v) else round(float(v), 1) for v in grid.ravel()],
        "points": [[round(float(lo), 5), round(float(la), 5)] for lo, la in zip(plon, plat)],
        "curve": curve,
    }
    out = HERE.parent / "cockpit_data.json"
    out.write_text(json.dumps(data, ensure_ascii=False), encoding="utf-8")
    print(f"已写出 {out}（{out.stat().st_size/1024:.0f} KB）")


if __name__ == "__main__":
    main()
