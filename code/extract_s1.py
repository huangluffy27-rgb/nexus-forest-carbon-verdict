"""提取 GEDI 足迹处的 Sentinel-1 RTC 后向散射（VV/VH），作为独立于光学的新特征。

S1 C 波段雷达与 GEDI 足迹无同源关系，是真正"新独立数据源"的候选。
选两个日期覆盖 AOI：升轨 2021-02-01（单景全覆盖）、降轨 2021-02-03（两片拼接，与 S2 同日）。
远程 /vsicurl 只读 AOI 窗口并按 4x 概览降采样到 40m，缓存到 s1_cache.npz。
"""
import time
from pathlib import Path

import numpy as np
import rasterio
import requests
from pyproj import Transformer
from rasterio.transform import Affine
from rasterio.windows import from_bounds

HERE = Path(__file__).resolve().parent
CACHE = HERE / "s1_cache.npz"
LON0, LAT0, LON1, LAT1 = 100.0, 24.31, 101.0, 25.0
FACTOR = 4  # 10m -> 40m

SESS = requests.Session()
SESS.trust_env = False
STAC = "https://planetarycomputer.microsoft.com/api/stac/v1/search"


def load_points():
    import csv
    rows = list(csv.DictReader(open(HERE / "footprints_s2.csv", encoding="utf-8")))
    return np.array([[float(r["lon"]), float(r["lat"])] for r in rows])


def fetch_items():
    tok = SESS.get("https://planetarycomputer.microsoft.com/api/sas/v1/token/sentinel-1-rtc",
                   timeout=30).json()["token"]
    out = []
    for dt in ("2021-02-01/2021-02-02", "2021-02-03/2021-02-04"):
        fs = SESS.post(STAC, json={"collections": ["sentinel-1-rtc"], "bbox": [100, 24.3, 101, 25],
                                   "datetime": dt, "limit": 20}, timeout=60).json()["features"]
        for f in fs:
            out.append(f)
    print("选中景：", [(f["id"][17:25], f["properties"]["sat:orbit_state"]) for f in out])
    return tok, out


def read_item(f, tok, pts, tag):
    res = {}
    for band in ("vv", "vh"):
        url = f["assets"][band]["href"] + "?" + tok
        t0 = time.time()
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR"):
            with rasterio.open("/vsicurl/" + url) as src:
                tr = Transformer.from_crs("EPSG:4326", src.crs, always_xy=True)
                xs, ys = [], []
                for lo, la in ((LON0, LAT0), (LON0, LAT1), (LON1, LAT0), (LON1, LAT1)):
                    x, y = tr.transform(lo, la)
                    xs.append(x)
                    ys.append(y)
                w = from_bounds(min(xs), min(ys), max(xs), max(ys), src.transform)
                # 只读与影像相交的部分，其余用 nodata 填充
                a = src.read(1, window=w, boundless=True, fill_value=-32768,
                             out_shape=(max(1, int(w.height / FACTOR)), max(1, int(w.width / FACTOR))))
                tf = src.window_transform(w)
                # 降采样后像元不是 10m，transform 需按 out_shape 缩放
                tf = tf * Affine.scale(w.width / a.shape[1], w.height / a.shape[0])
                # 采样：把足迹坐标投到影像 CRS
                px, py = tr.transform(pts[:, 0], pts[:, 1])
                inv = ~tf
                cols, rows = inv * (px, py)
                ok = ((rows >= 0) & (rows < a.shape[0]) & (cols >= 0) & (cols < a.shape[1]))
                v = np.full(len(pts), np.nan)
                v[ok] = a[np.clip(np.round(rows[ok]).astype(int), 0, a.shape[0] - 1),
                          np.clip(np.round(cols[ok]).astype(int), 0, a.shape[1] - 1)]
                v[v <= 0] = np.nan
                res[band] = v
                print(f"  {tag} {band}: {time.time()-t0:.0f}s  有值 {np.isfinite(v).sum()}/{len(v)}",
                      flush=True)
    return res


def main():
    pts = load_points()
    if CACHE.exists():
        d = np.load(CACHE, allow_pickle=True)
        if "vv_asc" in d:
            print("缓存已存在，跳过下载：", list(d.keys()))
            return
    tok, items = fetch_items()
    acc = {}
    for f in items:
        tag = f"{f['properties']['sat:orbit_state'][:3]}_{f['properties']['datetime'][:10]}"
        r = read_item(f, tok, pts, tag)
        for b in ("vv", "vh"):
            key = f"{b}_{tag}"
            acc[key] = r[b]
    np.savez_compressed(CACHE, **acc)
    print("已缓存", CACHE, "字段", list(acc))


if __name__ == "__main__":
    main()
