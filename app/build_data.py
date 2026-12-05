"""产品数据构建：把 1km 生物量图、Hansen 损失、GEDI 足迹整理到 app/data。"""
import csv
import json
from pathlib import Path

import numpy as np
import rasterio
from rasterio.windows import from_bounds

ROOT = Path(__file__).resolve().parents[1]
APP = Path(__file__).resolve().parent
DATA = APP / "data"
DATA.mkdir(exist_ok=True)

LON0, LAT0, LON1, LAT1 = 100.0, 24.31, 101.0, 25.0
URL = ("/vsicurl/https://storage.googleapis.com/earthenginepartners-hansen/"
       "GFC-2023-v1.11/Hansen_GFC-2023-v1.11_lossyear_30N_100E.tif")
YEARS = list(range(2019, 2024))


def main():
    base = json.load(open(ROOT / "cockpit_data.json", encoding="utf-8"))
    m = base["meta"]
    ny, nx = m["ny"], m["nx"]
    grid = np.array([np.nan if v is None else v for v in base["values"]], float).reshape(ny, nx)

    # Hansen 损失 → 1km 格 × 年（km²）
    with rasterio.open(URL) as src:
        win = from_bounds(LON0, LAT0, LON1, LAT1, src.transform)
        a = src.read(1, window=win)
        tf = src.window_transform(win)
    rows, cols = np.where((a >= 19) & (a <= 23))
    yv = 2000 + a[rows, cols].astype(int)
    lat = tf.f + (rows + 0.5) * tf.e
    lon = tf.c + (cols + 0.5) * tf.a
    dx = abs(tf.a) * 111320 * np.cos(np.deg2rad(lat))
    dy = abs(tf.e) * 110574
    area_km2 = dx * dy / 1e6
    ix = np.clip(((lon - m["lon0"]) / (m["lon1"] - m["lon0"]) * nx).astype(int), 0, nx - 1)
    iy = np.clip(((m["lat1"] - lat) / (m["lat1"] - m["lat0"]) * ny).astype(int), 0, ny - 1)
    loss = np.zeros((len(YEARS), ny, nx), float)
    for k, y in enumerate(YEARS):
        sel = yv == y
        np.add.at(loss[k], (iy[sel], ix[sel]), area_km2[sel])

    # GEDI 足迹（含轨道）
    fps = []
    for r in csv.DictReader(open(ROOT / "code" / "gedi_footprints_alltime.csv", encoding="utf-8")):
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
        fps.append((la, lo, float(r["agbd"]), o))

    out = {
        "meta": {
            "lon0": m["lon0"], "lon1": m["lon1"], "lat0": m["lat0"], "lat1": m["lat1"],
            "nx": nx, "ny": ny, "mu": m["mu"], "c0": m["c0"], "c1": m["c1"],
            "range_km": m["range_km"], "cell_ha": 100.0,
            "years": YEARS,
        },
        "biomass": [None if not np.isfinite(v) else round(float(v), 1) for v in grid.ravel()],
        "loss": [round(float(v), 5) for v in loss.ravel()],
        "footprints": [[round(a, 6), round(b, 6), round(c, 2), int(d)]
                       for a, b, c, d in fps],
    }
    (DATA / "product_data.json").write_text(json.dumps(out), encoding="utf-8")
    print(f"bio 有效 {int(np.isfinite(grid).sum())}，损失五年合计 {loss.sum():.2f} km²，"
          f"足迹 {len(fps)}，文件 {(DATA / 'product_data.json').stat().st_size/1e6:.1f} MB")


if __name__ == "__main__":
    main()
