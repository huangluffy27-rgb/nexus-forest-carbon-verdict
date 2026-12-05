"""测纹理特征能否突破 R²（空间结构信息，与光谱正交）。

诊断已排除"特征不足"（光谱指数无用）和"时间不匹配"（对齐更低）。
这里加一个完全不同类的信息：足迹周围 B08 局部标准差（冠层结构/空间异质性），
看能否把 R² 从 ~0.285 抬上去。
"""

import csv
from pathlib import Path

import numpy as np
import rasterio
from pyproj import Transformer
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import train_test_split

CSV_S2 = "footprints_s2.csv"
S2_DIR = Path("D:/S2_L2A")
SID = "S2B_MSIL2A_20210203T034949_R104_T47RPH_20210203T113928"
LON0, LAT0, LON1, LAT1 = 100.0, 24.31, 101.0, 25.0
GRID_M = 20
TR = Transformer.from_crs("EPSG:4326", "EPSG:32647", always_xy=True)


def r2(X, y):
    Xtr, Xte, ytr, yte = train_test_split(X, y, test_size=0.2, random_state=42)
    rf = RandomForestRegressor(n_estimators=150, min_samples_leaf=5, n_jobs=-1, random_state=42)
    rf.fit(Xtr, ytr)
    p = rf.predict(Xte)
    return 1 - ((yte - p) ** 2).sum() / ((yte - yte.mean()) ** 2).sum()


def main():
    rows = list(csv.DictReader(open(CSV_S2, encoding="utf-8")))
    lat = np.array([float(r["lat"]) for r in rows])
    lon = np.array([float(r["lon"]) for r in rows])
    X = np.array([[float(r["B04"]), float(r["B08"]), float(r["B11"]), float(r["B12"])]
                  for r in rows])
    y = np.array([float(r["agbd"]) for r in rows])
    n = len(y)
    ndvi = (X[:, 1] - X[:, 0]) / (X[:, 1] + X[:, 0] + 1e-6)
    ndii = (X[:, 1] - X[:, 2]) / (X[:, 1] + X[:, 2] + 1e-6)
    Xbase = np.column_stack([X, ndvi, ndii])

    # 读 B08 重采样到 20m，算 5x5 局部标准差（纹理）
    x0, y1 = TR.transform(LON0, LAT1)
    x1, y0 = TR.transform(LON1, LAT0)
    tw = max(1, int((x1 - x0) / GRID_M))
    th = max(1, int((y1 - y0) / GRID_M))
    p = next(S2_DIR.glob(f"*{SID}_B08.tif"))
    with rasterio.open(p) as src:
        r0, c0 = src.index(x0, y1)
        r1, c1 = src.index(x1, y0)
        win = ((max(0, r0), min(src.height, r1)), (max(0, c0), min(src.width, c1)))
        img = src.read(1, window=win, out_shape=(th, tw)).astype(np.float32)

    xs, ys = TR.transform(lon, lat)
    cols = ((xs - x0) / GRID_M).astype(int)
    rws = ((y1 - ys) / GRID_M).astype(int)
    k = 2
    loc_std = np.full(n, np.nan)
    for i in range(n):
        r, c = rws[i], cols[i]
        if k <= r < th - k and k <= c < tw - k:
            loc_std[i] = img[r - k:r + k + 1, c - k:c + k + 1].std()

    valid = ~np.isnan(loc_std)
    print(f"足迹 {n}，有效纹理 {valid.sum()}，B08 局部 std 均值 {np.nanmean(loc_std):.1f}")

    Xtex = np.column_stack([Xbase, np.nan_to_num(loc_std)])
    print("\n=== 纹理增益 ===")
    print(f"基础+指数（全部）        R² = {r2(Xbase, y):.3f}")
    print(f"基础+指数（有效子集）    R² = {r2(Xbase[valid], y[valid]):.3f}")
    print(f"基础+指数+纹理（有效）   R² = {r2(Xtex[valid], y[valid]):.3f}")


if __name__ == "__main__":
    main()
