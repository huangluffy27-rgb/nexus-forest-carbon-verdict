"""LULUCF 损失排放审计原型。

输入：Hansen GFC-2023 损失年份（/vsicurl 直读）+ 1km 生物量图（cockpit_data.json）
输出：逐年排放与 95% 区间、热点网格、PNG 图、JSON/CSV

假设（全部写明，便于替换）：
  - 损失生物量在当年全部释放；燃烧/分解因子 CF ~ U(0.5, 0.9)
  - 生物量相对误差 ±13%（95%，沿用检测校准后的区域均值区间）
  - 损失面积相对误差 ±15%（95%，Hansen 未本地验证）
  - 碳比例 0.47，CO2/C = 44/12
"""

import csv
import json
from pathlib import Path

import numpy as np
import rasterio
from rasterio.windows import from_bounds

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
URL = ("/vsicurl/https://storage.googleapis.com/earthenginepartners-hansen/"
       "GFC-2023-v1.11/Hansen_GFC-2023-v1.11_lossyear_30N_100E.tif")
LON0, LAT0, LON1, LAT1 = 100.0, 24.31, 101.0, 25.0
YEARS = [2019, 2020, 2021, 2022, 2023]
C_FRAC = 0.47
CO2_C = 44 / 12
CF_MID = 0.7
N_MC = 20000
SEED = 20261205


def load_map():
    d = json.load(open(ROOT / "cockpit_data.json", encoding="utf-8"))
    m = d["meta"]
    grid = np.array([np.nan if v is None else v for v in d["values"]],
                    dtype=float).reshape(m["ny"], m["nx"])
    return grid, m


def main():
    with rasterio.open(URL) as src:
        win = from_bounds(LON0, LAT0, LON1, LAT1, src.transform)
        a = src.read(1, window=win)
        tf = src.window_transform(win)
    rows, cols = np.where((a >= 19) & (a <= 23))
    year = 2000 + a[rows, cols].astype(int)
    lat = tf.f + (rows + 0.5) * tf.e
    lon = tf.c + (cols + 0.5) * tf.a
    # 逐像元面积（m²）
    dx = abs(tf.a) * 111320 * np.cos(np.deg2rad(lat))
    dy = abs(tf.e) * 110574
    area_m2 = dx * dy
    area_ha = area_m2 / 1e4

    grid, m = load_map()
    ix = np.clip(((lon - m["lon0"]) / (m["lon1"] - m["lon0"]) * m["nx"]).astype(int),
                 0, m["nx"] - 1)
    iy = np.clip(((m["lat1"] - lat) / (m["lat1"] - m["lat0"]) * m["ny"]).astype(int),
                 0, m["ny"] - 1)
    agb = grid[iy, ix]
    ok = np.isfinite(agb)
    print(f"损失像元 {len(rows)}，生物量有效 {ok.mean()*100:.1f}%，均值 {agb[ok].mean():.0f} Mg/ha")

    # 基础量（CF=1）：Mg CO2
    base = agb * area_ha * C_FRAC * CO2_C

    rng = np.random.default_rng(SEED)
    bio_mult = np.clip(rng.normal(1, 0.13 / 1.96, N_MC), 0.6, 1.4)
    area_mult = np.clip(rng.normal(1, 0.15 / 1.96, N_MC), 0.6, 1.4)
    cf = rng.uniform(0.5, 0.9, N_MC)

    out = {"years": [], "total": {}, "hotspots": []}
    per_year_draws = {}
    for yv in YEARS:
        s = base[year == yv]
        if s.size == 0:
            continue
        draws = s.sum() * bio_mult * area_mult * cf / 1e6  # Mt CO2
        per_year_draws[yv] = draws
        out["years"].append({
            "year": yv,
            "loss_km2": round(float(area_m2[year == yv].sum() / 1e6), 2),
            "mean_Mt": round(float(draws.mean()), 3),
            "p2_5": round(float(np.percentile(draws, 2.5)), 3),
            "p97_5": round(float(np.percentile(draws, 97.5)), 3),
        })

    total_draws = base.sum() * bio_mult * area_mult * cf / 1e6
    out["total"] = {
        "loss_km2": round(float(area_m2.sum() / 1e6), 2),
        "mean_Mt": round(float(total_draws.mean()), 3),
        "p2_5": round(float(np.percentile(total_draws, 2.5)), 3),
        "p97_5": round(float(np.percentile(total_draws, 97.5)), 3),
        "cf_mid_Mt": round(float(base.sum() * CF_MID / 1e6), 3),
    }

    # 热点：按 1km 网格聚合（CF=0.7）
    ny, nx = grid.shape
    hot = np.zeros((ny, nx))
    np.add.at(hot, (iy, ix), base * CF_MID)
    flat = np.argsort(hot.ravel())[::-1][:10]
    for idx in flat:
        r, c = divmod(int(idx), nx)
        if hot[r, c] <= 0:
            continue
        out["hotspots"].append({
            "lon": round(float(m["lon0"] + (c + 0.5) * (m["lon1"] - m["lon0"]) / nx), 4),
            "lat": round(float(m["lat1"] - (r + 0.5) * (m["lat1"] - m["lat0"]) / ny), 4),
            "MgCO2": round(float(hot[r, c]), 0),
        })

    (ROOT / "emission_audit.json").write_text(
        json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8")
    with open(ROOT / "emission_by_year.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["year", "loss_km2", "mean_Mt", "p2_5", "p97_5"])
        for r in out["years"]:
            w.writerow([r["year"], r["loss_km2"], r["mean_Mt"], r["p2_5"], r["p97_5"]])

    print("\n年份  损失km²  排放均值  95%区间 (Mt CO2)")
    for r in out["years"]:
        print(f"{r['year']}  {r['loss_km2']:6.2f}  {r['mean_Mt']:7.3f}  "
              f"[{r['p2_5']:.3f}, {r['p97_5']:.3f}]")
    t = out["total"]
    print(f"合计  {t['loss_km2']:6.2f}  {t['mean_Mt']:7.3f}  "
          f"[{t['p2_5']:.3f}, {t['p97_5']:.3f}]")
    print(f"CF=0.7 点估计 {t['cf_mid_Mt']:.3f} Mt")
    print("\nTop 热点：")
    for h in out["hotspots"][:5]:
        print(f"  ({h['lon']}, {h['lat']})  {h['MgCO2']:.0f} Mg CO2")

    # 图
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei"]
        plt.rcParams["axes.unicode_minus"] = False
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.6))
        ys = [r["mean_Mt"] for r in out["years"]]
        lo = [r["mean_Mt"] - r["p2_5"] for r in out["years"]]
        hi = [r["p97_5"] - r["mean_Mt"] for r in out["years"]]
        ax1.bar([str(r["year"]) for r in out["years"]], ys, yerr=[lo, hi],
                color="#2f855a", capsize=4)
        ax1.set_ylabel("排放（Mt CO2/年）")
        ax1.set_title("逐年森林损失排放（95% 区间）")
        im = ax2.imshow(hot / 1e3, extent=[m["lon0"], m["lon1"], m["lat0"], m["lat1"]],
                        origin="upper", cmap="inferno", aspect="auto")
        ax2.set_title("损失排放大热点（千 Mg CO2 / 1km 格）")
        ax2.set_xlabel("经度")
        ax2.set_ylabel("纬度")
        fig.colorbar(im, ax=ax2, shrink=0.8)
        fig.tight_layout()
        fig.savefig(ROOT / "损失排放审计.png", dpi=160)
        print(f"\n已出图 {ROOT / '损失排放审计.png'}")
    except Exception as e:
        print("绘图失败：", e)


if __name__ == "__main__":
    main()
