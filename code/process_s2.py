"""提取 GEDI 足迹位置的 Sentinel-2 光谱值 + 云覆盖频率。

输入：
  - gedi_footprints_alltime.csv（合格足迹）
  - D:/S2_L2A/ 下的光谱景（B04/B08/B11/B12/SCL）+ 6 景 SCL

输出：
  - footprints_s2.csv：lat, lon, agbd, B04, B08, B11, B12, NDVI, scl, cloud_freq

有效 AOI：T47RPH 覆盖范围 [100, 24.31, 101, 25]
"""

import csv
from pathlib import Path

import numpy as np
import rasterio
from pyproj import Transformer

HERE = Path(__file__).resolve().parent
CSV = HERE / "gedi_footprints_alltime.csv"
S2_DIR = Path("D:/S2_L2A")
OUT = HERE / "footprints_s2.csv"

# 有效 AOI（T47RPH 覆盖范围）
LON0, LAT0, LON1, LAT1 = 100.0, 24.31, 101.0, 25.0

CLOUD_CLASSES = {3, 8, 9, 10}   # 云影 / 中高概率云 / 薄卷云

SPECTRAL_ID = "S2B_MSIL2A_20210203T034949_R104_T47RPH_20210203T113928"


def load_footprints():
    rows = []
    with open(CSV, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r["quality_flag"] != "1" or r["degrade_flag"] != "0":
                continue
            lat, lon = float(r["lat"]), float(r["lon"])
            if not (LON0 <= lon <= LON1 and LAT0 <= lat <= LAT1):
                continue
            rows.append((lat, lon, float(r["agbd"])))
    return rows


# 经纬度 -> UTM 47N（Sentinel-2 影像的 CRS）
TRANSFORMER = Transformer.from_crs("EPSG:4326", "EPSG:32647", always_xy=True)


def sample_band(path, coords):
    """coords: [(lon, lat), ...]，返回该波段在这些点的值数组。"""
    xs, ys = TRANSFORMER.transform([c[0] for c in coords], [c[1] for c in coords])
    xy = list(zip(xs, ys))
    with rasterio.open(path) as src:
        vals = np.array([v[0] for v in src.sample(xy, indexes=1)])
    return vals


def main():
    rows = load_footprints()
    n = len(rows)
    print(f"有效 AOI 内合格足迹：{n}")
    coords = [(lon, lat) for lat, lon, _ in rows]

    # 光谱波段
    bands = {}
    for b in ("B04", "B08", "B11", "B12"):
        p = next(S2_DIR.glob(f"*{SPECTRAL_ID}_{b}.tif"))
        print(f"读取 {b} ...")
        bands[b] = sample_band(p, coords)

    # SCL（光谱景）+ 6 景云频率
    scl_spectral = next(S2_DIR.glob(f"*{SPECTRAL_ID}_SCL.tif"))
    scl = sample_band(scl_spectral, coords)
    print(f"读取光谱景 SCL ...")

    scl_files = sorted(S2_DIR.glob("*_SCL.tif"))
    scl_files = [p for p in scl_files if SPECTRAL_ID not in p.name]
    print(f"云频率 SCL 景数：{len(scl_files)}")
    cloud_counts = np.zeros(n, dtype=int)
    for p in scl_files:
        s = sample_band(p, coords)
        cloud_counts += np.isin(s, list(CLOUD_CLASSES))
    cloud_freq = cloud_counts / len(scl_files)

    # NDVI
    b04 = bands["B04"].astype(float)
    b08 = bands["B08"].astype(float)
    ndvi = (b08 - b04) / (b08 + b04 + 1e-6)

    # 写 CSV
    with open(OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["lat", "lon", "agbd", "B04", "B08", "B11", "B12",
                    "NDVI", "scl", "cloud_freq"])
        for i, (lat, lon, agbd) in enumerate(rows):
            w.writerow([lat, lon, agbd, bands["B04"][i], bands["B08"][i],
                        bands["B11"][i], bands["B12"][i], round(ndvi[i], 4),
                        int(scl[i]), round(cloud_freq[i], 4)])

    print(f"\n已写出 {OUT}（{n} 行）")
    print(f"云覆盖频率：均值 {cloud_freq.mean():.3f}，"
          f"完全无云 { (cloud_freq == 0).sum() / n:.1%}")
    print(f"B04 均值 {bands['B04'].mean():.0f}，B08 均值 {bands['B08'].mean():.0f}")
    print(f"NDVI 均值 {ndvi.mean():.3f}")


if __name__ == "__main__":
    main()
