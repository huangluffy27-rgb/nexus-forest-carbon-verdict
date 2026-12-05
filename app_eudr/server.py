"""林证 ForestProof · EUDR 供应商地块核验 —— FastAPI 后端。

启动：python -m uvicorn app_eudr.server:app --port 8100
数据：Hansen GFC-2024 v1.12（GCS 直读，不落盘）
"""
import math
import os
import subprocess
from collections import defaultdict
from pathlib import Path

import numpy as np
import rasterio
from fastapi import FastAPI
from fastapi.responses import JSONResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel
from rasterio.windows import from_bounds

APP = Path(__file__).resolve().parent
VERSION = "GFC-2024-v1.12"
BASE = ("https://storage.googleapis.com/earthenginepartners-hansen/"
        f"{VERSION}/Hansen_{VERSION}")
CACHE = Path(os.environ.get("EUDDR_CACHE", "D:/S2_L2A/EUDRI_tiles"))
CUTOFF_YEAR = 2020          # EUDR 截止日 2020-12-31
POST_CODE = CUTOFF_YEAR - 2000 + 1   # Hansen lossyear 编码：21 起算 2021 年损失
FOREST_THRESHOLD = 10       # treecover2000 >= 10% 视为森林（FAO 下限）
BUFFER_M = 50
DEFAULT_RADIUS = 50

app = FastAPI(title="林证 ForestProof")


class Plot(BaseModel):
    id: str
    lat: float
    lon: float
    radius_m: float = DEFAULT_RADIUS
    commodity: str = ""


class AssessIn(BaseModel):
    plots: list[Plot]


def tile_name(lat, lon):
    top = math.ceil(lat / 10.0) * 10
    left = math.floor(lon / 10.0) * 10
    ns = "N" if top >= 0 else "S"
    ew = "E" if left >= 0 else "W"
    return f"{abs(int(top)):02d}{ns}_{abs(int(left)):03d}{ew}", top, left


def layer_path(tile, layer):
    """本地缓存优先；首次使用下载 ~100MB 瓦片，之后毫秒级。"""
    local = CACHE / f"{tile}_{layer}.tif"
    if local.exists() and local.stat().st_size > 1_000_000:
        return str(local)
    url = f"{BASE}_{layer}_{tile}.tif"
    try:
        CACHE.mkdir(parents=True, exist_ok=True)
        part = local.with_suffix(".part")
        r = subprocess.run(["curl.exe", "-sS", "-L", "--max-time", "900",
                            "-o", str(part), url], capture_output=True)
        if r.returncode == 0 and part.exists() and part.stat().st_size > 1_000_000:
            part.rename(local)
            return str(local)
    except Exception:
        pass
    return f"/vsicurl/{url}"


def read_layer(tile, layer, bbox):
    path = layer_path(tile, layer)
    with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR"):
        with rasterio.open(path) as src:
            win = from_bounds(*bbox, src.transform)
            arr = src.read(1, window=win, boundless=True, fill_value=0)
            tf = src.window_transform(win)
    return arr, tf


def pixel_lonlat(arr_shape, tf):
    rows, cols = np.indices(arr_shape)
    lon = tf.c + (cols + 0.5) * tf.a
    lat = tf.f + (rows + 0.5) * tf.e
    return lon, lat


def assess_group(tile, plots, top, left):
    lat0 = min(p.lat for p in plots) - 0.02
    lat1 = max(p.lat for p in plots) + 0.02
    lon0 = min(p.lon for p in plots) - 0.02
    lon1 = max(p.lon for p in plots) + 0.02
    # 只读瓦片内部分；越界部分会由 boundless 填 0，靠近边界的点单独提示
    bbox = (max(lon0, left), max(lat0, top - 10), min(lon1, left + 10), min(lat1, top))
    tc, tf_tc = read_layer(tile, "treecover2000", bbox)
    ls, _ = read_layer(tile, "lossyear", bbox)
    plon, plat = pixel_lonlat(tc.shape, tf_tc)

    out = []
    for p in plots:
        dlat = (plat - p.lat) * 110574.0
        dlon = (plon - p.lon) * 111320.0 * math.cos(math.radians(p.lat))
        dist = np.hypot(dlat, dlon)
        inside = dist <= p.radius_m
        ring = (dist > p.radius_m) & (dist <= p.radius_m + BUFFER_M)
        n = int(inside.sum())
        if n == 0:
            out.append({"id": p.id, "lat": p.lat, "lon": p.lon, "risk": "gap",
                        "reason": "数据缺口（瓦片外或分辨率不足）", "area_ha": 0,
                        "forest_frac": None, "loss_ha": None, "buffer_loss_ha": None,
                        "loss_years": {}, "tile": tile, "commodity": p.commodity})
            continue
        forest = inside & (tc >= FOREST_THRESHOLD)
        forest_frac = float(forest.sum()) / n
        post = forest & (ls >= POST_CODE)
        px_ha = 30.0 * 30.0 / 1e4
        loss_ha = float(post.sum()) * px_ha
        ring_loss = ring & (ls >= POST_CODE)
        buffer_ha = float(ring_loss.sum()) * px_ha
        # Hansen lossyear 编码为 1..24（2001..2024）
        years = {}
        for code in np.unique(ls[post]):
            years[int(2000 + int(code))] = int((post & (ls == code)).sum())

        if loss_ha > 0:
            risk, reason = "high", f"地块内 2021 年后森林损失 {loss_ha:.2f} ha"
        elif buffer_ha > 0:
            risk, reason = "medium", f"周边 {BUFFER_M}m 内有森林损失 {buffer_ha:.2f} ha"
        elif forest_frac < 0.10:
            risk, reason = "na", "2020 年基线非森林（不适用/需人工复核）"
        else:
            risk, reason = "low", "未检出 2021 年后损失"

        out.append({
            "id": p.id, "lat": round(p.lat, 6), "lon": round(p.lon, 6),
            "radius_m": p.radius_m, "area_ha": round(math.pi * p.radius_m ** 2 / 1e4, 3),
            "forest_frac": round(forest_frac, 3), "loss_ha": round(loss_ha, 3),
            "buffer_loss_ha": round(buffer_ha, 3), "risk": risk, "reason": reason,
            "loss_years": years, "tile": tile, "commodity": p.commodity,
        })
    return out


@app.get("/api/health")
def health():
    return {"ok": True, "dataset": VERSION, "cutoff": CUTOFF_YEAR,
            "forest_threshold": FOREST_THRESHOLD}


@app.post("/api/assess")
def assess(req: AssessIn):
    plots = [p for p in req.plots if -90 <= p.lat <= 90 and -180 <= p.lon <= 180]
    if not plots:
        return JSONResponse({"error": "没有有效地块"}, status_code=400)
    if len(plots) > 200:
        return JSONResponse({"error": "MVP 单次最多 200 块"}, status_code=400)

    groups = defaultdict(list)
    for p in plots:
        name, top, left = tile_name(p.lat, p.lon)
        groups[(name, top, left)].append(p)

    results = []
    for (name, top, left), ps in groups.items():
        try:
            results += assess_group(name, ps, top, left)
        except Exception as e:
            for p in ps:
                results.append({"id": p.id, "lat": p.lat, "lon": p.lon, "risk": "gap",
                                "reason": f"读取失败：{type(e).__name__}", "area_ha": 0,
                                "forest_frac": None, "loss_ha": None,
                                "buffer_loss_ha": None, "loss_years": {},
                                "tile": name, "commodity": p.commodity})

    order = {p.id: i for i, p in enumerate(plots)}
    results.sort(key=lambda r: order.get(r["id"], 999))
    high = [r for r in results if r["risk"] == "high"]
    summary = {
        "n": len(results),
        "high": len(high),
        "medium": sum(1 for r in results if r["risk"] == "medium"),
        "low": sum(1 for r in results if r["risk"] == "low"),
        "na": sum(1 for r in results if r["risk"] == "na"),
        "gap": sum(1 for r in results if r["risk"] == "gap"),
        "area_ha": round(sum(r.get("area_ha") or 0 for r in results), 2),
        "loss_ha": round(sum(r.get("loss_ha") or 0 for r in results), 3),
        "dataset": VERSION,
    }
    return {"summary": summary, "results": results}


app.mount("/", StaticFiles(directory=APP / "static", html=True), name="static")
