"""快速侦察：AOI 内 Hansen 树冠损失（2019–2023）与潜在排放量级。"""
import json
from pathlib import Path

import numpy as np
import rasterio
from rasterio.windows import from_bounds

HERE = Path(__file__).resolve().parent
URL = ("/vsicurl/https://storage.googleapis.com/earthenginepartners-hansen/"
       "GFC-2023-v1.11/Hansen_GFC-2023-v1.11_lossyear_30N_100E.tif")
LON0, LAT0, LON1, LAT1 = 100.0, 24.31, 101.0, 25.0

with rasterio.open(URL) as src:
    print("CRS", src.crs, "res", src.res, "size", src.width, src.height)
    win = from_bounds(LON0, LAT0, LON1, LAT1, src.transform)
    a = src.read(1, window=win)
    tf = src.window_transform(win)
print("窗口", a.shape, "唯一值", np.unique(a)[:15], "...")

rows, cols = np.where((a >= 19) & (a <= 23))
print("2019–2023 损失像元", len(rows))
if len(rows):
    lat = tf.f + (rows + 0.5) * tf.e
    lon = tf.c + (cols + 0.5) * tf.a
    dx_m = abs(tf.a) * 111320 * np.cos(np.deg2rad(lat.mean()))
    dy_m = abs(tf.e) * 110574
    area_km2 = len(rows) * dx_m * dy_m / 1e6
    print(f"损失面积约 {area_km2:.2f} km²（单像元 {dx_m*dy_m:.0f} m²）")
    y, c = np.unique(a[rows, cols], return_counts=True)
    for yy, cc in zip(y, c):
        print(f"  {2000+int(yy)}: {cc*dx_m*dy_m/1e6:.2f} km²")

    # 用驾驶舱的 1km 生物量图取损失点生物量
    d = json.load(open(HERE.parent / "cockpit_data.json", encoding="utf-8"))
    M = d["meta"]
    grid = np.array([np.nan if v is None else v for v in d["values"]]).reshape(M["ny"], M["nx"])
    ix = np.clip(((lon - M["lon0"]) / (M["lon1"] - M["lon0"]) * M["nx"]).astype(int), 0, M["nx"] - 1)
    iy = np.clip(((M["lat1"] - lat) / (M["lat1"] - M["lat0"]) * M["ny"]).astype(int), 0, M["ny"] - 1)
    bio = grid[iy, ix]
    ok = np.isfinite(bio)
    print(f"损失点生物量：有效 {ok.mean()*100:.0f}%，均值 {bio[ok].mean():.0f} Mg/ha")

    cell_ha = dx_m * dy_m / 1e4
    agb_Mg = np.nansum(bio * cell_ha)
    co2 = agb_Mg * 0.47 * 44 / 12
    print(f"潜在排放（假设全部燃烧、CF=1）：{co2/1e6:.2f} Mt CO2")
    print(f"若 CF=0.9：{co2*0.9/1e6:.2f} Mt CO2；若 CF=0.5：{co2*0.5/1e6:.2f} Mt")
