"""碳证据 · LULUCF 核验台 —— FastAPI 后端。

启动：python -m uvicorn app.server:app --port 8000
"""
import json
import math
from pathlib import Path

import numpy as np
from fastapi import FastAPI
from fastapi.responses import JSONResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel
from pyproj import Transformer
from scipy.spatial import cKDTree

APP = Path(__file__).resolve().parent
DATA = json.load(open(APP / "data" / "product_data.json", encoding="utf-8"))
M = DATA["meta"]
NY, NX = M["ny"], M["nx"]
BIO = np.array([np.nan if v is None else v for v in DATA["biomass"]], float).reshape(NY, NX)
LOSS = np.array(DATA["loss"], float).reshape(len(M["years"]), NY, NX)
FP = np.array(DATA["footprints"], float)
FP_LAT, FP_LON, FP_AGB, FP_TRACK = FP[:, 0], FP[:, 1], FP[:, 2], FP[:, 3]

LON = M["lon0"] + (np.arange(NX) + 0.5) * (M["lon1"] - M["lon0"]) / NX
LAT = M["lat1"] - (np.arange(NY) + 0.5) * (M["lat1"] - M["lat0"]) / NY
LON2, LAT2 = np.meshgrid(LON, LAT)
TR = Transformer.from_crs("EPSG:4326", "EPSG:32647", always_xy=True)
X2, Y2 = TR.transform(LON2, LAT2)
X2, Y2 = np.asarray(X2), np.asarray(Y2)

C0, C1, RANGE = float(M["c0"]), float(M["c1"]), float(M["range_km"])
CELL_HA = float(M["cell_ha"])
C_FRAC, CO2_C = 0.47, 44 / 12
CF_MID, COST_PLOT = 0.7, 750
YEARS = M["years"]
SEED = 20261205

app = FastAPI(title="碳证据 · LULUCF 核验台")


def cov(d):
    t = np.minimum(np.asarray(d) / RANGE, 1.0)
    return C1 * (1 - 1.5 * t + 0.5 * t ** 3)


@app.get("/api/meta")
def meta():
    return {
        "meta": M,
        "default_bbox": [M["lon0"], M["lat0"], M["lon1"], M["lat1"]],
        "biomass": [None if not np.isfinite(v) else round(float(v), 1) for v in BIO.ravel()],
        "loss_total": [round(float(v), 4) for v in LOSS.sum(axis=0).ravel()],
        "n_footprints": int(len(FP)),
        "n_tracks": int(len(np.unique(FP_TRACK[FP_TRACK >= 0]))),
    }


class AssessIn(BaseModel):
    bbox: list[float]
    declared_mt: float = 0.0
    tolerance: float = 0.10


@app.post("/api/assess")
def assess(req: AssessIn):
    lon0, lat0, lon1, lat1 = req.bbox
    lon0, lon1 = sorted([lon0, lon1])
    lat0, lat1 = sorted([lat0, lat1])
    tol = min(max(req.tolerance, 0.02), 0.5)

    cmask = (LON2 >= lon0) & (LON2 <= lon1) & (LAT2 >= lat0) & (LAT2 <= lat1) & np.isfinite(BIO)
    ncell = int(cmask.sum())
    if ncell < 4:
        return JSONResponse({"error": "所选区域太小或不在数据范围内"}, status_code=400)
    agb_cells = BIO[cmask]
    f_mean = float(agb_cells.mean())
    area_km2 = ncell * 1.0
    total_ha = ncell * CELL_HA

    # 足迹与 PPI 校正
    fmask = ((FP_LON >= lon0) & (FP_LON <= lon1) & (FP_LAT >= lat0) & (FP_LAT <= lat1)
             & (FP_TRACK >= 0))
    fla, flo, fagb, ftr = FP_LAT[fmask], FP_LON[fmask], FP_AGB[fmask], FP_TRACK[fmask]
    nfp = int(len(fagb))
    ix = np.clip(((flo - M["lon0"]) / (M["lon1"] - M["lon0"]) * NX).astype(int), 0, NX - 1)
    iy = np.clip(((M["lat1"] - fla) / (M["lat1"] - M["lat0"]) * NY).astype(int), 0, NY - 1)
    f_fp = BIO[iy, ix]
    ok = np.isfinite(f_fp)
    resid = fagb[ok] - f_fp[ok]
    trk = ftr[ok]

    tracks = np.unique(trk)
    nt = len(tracks)
    corr = 0.0
    corr_lo = corr_hi = None
    se_g = None
    if nt >= 3 and len(resid) >= 30:
        ns = np.array([np.sum(trk == t) for t in tracks], float)
        ms = np.array([np.mean(resid[trk == t]) for t in tracks])
        corr = float((ns * ms).sum() / ns.sum())
        rng = np.random.default_rng(SEED)
        boots = np.empty(1000)
        for b in range(1000):
            pick = rng.integers(0, nt, nt)
            w = ns[pick]
            boots[b] = (w * ms[pick]).sum() / w.sum()
        corr_lo, corr_hi = np.percentile(boots, [2.5, 97.5])
        se_g = float(np.std(boots) / (f_mean + corr))
    est_agb = f_mean + corr
    stock_mt = est_agb * total_ha * C_FRAC * CO2_C / 1e6
    stock_lo = stock_hi = None
    if corr_lo is not None:
        stock_lo = (f_mean + corr_lo) * total_ha * C_FRAC * CO2_C / 1e6
        stock_hi = (f_mean + corr_hi) * total_ha * C_FRAC * CO2_C / 1e6

    # 采样设计：区域内的克里金先验方差
    cx, cy = X2[cmask], Y2[cmask]
    m = len(cx)
    if m <= 600:
        dd = np.hypot(cx[:, None] - cx[None, :], cy[:, None] - cy[None, :]) / 1000.0
        c_dom = float(cov(dd).mean())
    else:
        rng = np.random.default_rng(SEED + 1)
        a = rng.integers(0, m, 30000)
        b = rng.integers(0, m, 30000)
        c_dom = float(cov(np.hypot(cx[a] - cx[b], cy[a] - cy[b]) / 1000.0).mean())

    # 空间均衡序列
    order, dmin = [], np.full(m, 1e18)
    if nfp:
        tree = cKDTree(np.column_stack([X2[iy[ok], ix[ok]], Y2[iy[ok], ix[ok]]]))
        d0, _ = tree.query(np.column_stack([cx, cy]))
        start = int(np.argmax(d0))
    else:
        start = 0
    for k in range(min(400, m)):
        if k == 0:
            i = start
        else:
            i = int(np.argmax(dmin))
        order.append(i)
        dmin = np.minimum(dmin, np.hypot(cx - cx[i], cy - cy[i]) / 1000.0)

    checkpoints = list(range(0, len(order) + 1, 25))
    curve = []
    for n in checkpoints:
        if n == 0:
            var = c_dom
        else:
            s = order[:n]
            sx, sy = cx[s], cy[s]
            D = np.hypot(sx[:, None] - sx[None, :], sy[:, None] - sy[None, :]) / 1000.0
            K = cov(D) + C0 * np.eye(n)
            DG = np.hypot(sx[:, None] - cx[None, :], sy[:, None] - cy[None, :]) / 1000.0
            k = cov(DG).mean(axis=1)
            var = c_dom - float(k @ np.linalg.solve(K, k))
        var = max(var, 1e-6)
        hw = 1.96 * math.sqrt(var) / max(est_agb, 1e-6)
        if se_g is not None and n > 0:
            se_p = hw / 1.96
            hw_c = 1.96 / math.sqrt(1 / se_g ** 2 + 1 / se_p ** 2)
        else:
            hw_c = None
        curve.append((n, hw, hw_c))

    def first_n(idx):
        for n, hw, hwc in curve:
            v = hw if idx == 1 else hwc
            if v is not None and v <= tol:
                return n
        return None

    n_plot = first_n(1)
    n_comb = first_n(2)
    rec = n_comb if n_comb else n_plot

    # 损失排放
    loss_by_year = []
    base_total = 0.0
    for k, y in enumerate(YEARS):
        cell_loss = LOSS[k][cmask]
        total_km2 = float(cell_loss.sum())
        base = float(np.nansum(agb_cells * cell_loss * CELL_HA * C_FRAC * CO2_C)) / 1e6
        loss_by_year.append({"year": y, "loss_km2": round(total_km2, 3),
                             "mt": round(base * CF_MID, 4), "base": base})
        base_total += base
    rng = np.random.default_rng(SEED + 2)
    draws = (base_total * np.clip(rng.normal(1, 0.13 / 1.96, 6000), 0.6, 1.4)
             * np.clip(rng.normal(1, 0.15 / 1.96, 6000), 0.6, 1.4)
             * rng.uniform(0.5, 0.9, 6000))
    emis = {
        "total_mt": round(float(draws.mean()), 4),
        "lo": round(float(np.percentile(draws, 2.5)), 4),
        "hi": round(float(np.percentile(draws, 97.5)), 4),
        "loss_km2": round(sum(r["loss_km2"] for r in loss_by_year), 3),
        "by_year": [{"year": r["year"], "mt": round(r["base"] * CF_MID, 4),
                     "loss_km2": r["loss_km2"]} for r in loss_by_year],
    }

    # 判决
    warnings = []
    if nt < 20:
        warnings.append(f"仅有 {nt} 条轨道，区间可能偏窄")
    if nfp < 100:
        warnings.append("足迹少于 100，校正不稳定")
    warnings.append("损失≠毁林：Hansen 含采伐、农地转换与火灾")
    warnings.append("生物量为模型外推（R²=0.276），不含地下/土壤碳")

    declared = float(req.declared_mt or 0)
    verdict = "no_declared"
    gap = None
    required_lower = None
    if declared > 0:
        required_lower = declared * (1 - tol)
        if stock_lo is None:
            verdict = "insufficient"
        else:
            verdict = "can" if stock_lo >= required_lower else "cannot"
            gap = max(0.0, required_lower - stock_lo)

    return {
        "bbox": [lon0, lat0, lon1, lat1],
        "area_km2": round(area_km2, 2),
        "cells": ncell,
        "tracks": int(nt),
        "footprints": nfp,
        "biomass_mean": round(est_agb, 1),
        "f_mean": round(f_mean, 1),
        "correction": round(corr, 2),
        "stock_mt": round(stock_mt, 4),
        "stock_lo": None if stock_lo is None else round(stock_lo, 4),
        "stock_hi": None if stock_hi is None else round(stock_hi, 4),
        "rel_halfwidth": None if stock_lo is None else round((stock_hi - stock_lo) / 2 / stock_mt, 4),
        "declared_mt": declared,
        "tolerance": tol,
        "required_lower": None if required_lower is None else round(required_lower, 4),
        "verdict": verdict,
        "gap_mt": None if gap is None else round(gap, 4),
        "plots": {
            "target_tol": tol,
            "plot_only": n_plot,
            "combined": n_comb,
            "recommended": rec,
            "cost_usd": None if rec is None else rec * COST_PLOT,
            "curve": [[n, round(hw, 4), None if hwc is None else round(hwc, 4)]
                      for n, hw, hwc in curve],
        },
        "emissions": emis,
        "warnings": warnings,
        "assumption": {"vario": [C0, C1, RANGE], "cf": [0.5, 0.9], "cost_per_plot": COST_PLOT},
    }


app.mount("/", StaticFiles(directory=APP / "static", html=True), name="static")
