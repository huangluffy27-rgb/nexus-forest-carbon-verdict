"""诊断 R²=0.276 的根因：时间不匹配 还是 特征不足？

背景：之前用单景 Sentinel-2(2021-02) + 基础 4 波段 + RF，R²=0.276。
但 GEDI 足迹横跨 2019-2023，S2 只有 2021-02 一景 → 时间差可能淹没信号。

本脚本零成本诊断（不下载任何新数据）：
  A. 全部足迹 + 基础特征        （复现 0.276）
  B. 全部足迹 + 增强特征        （加光谱指数，测"特征是否不够"）
  C. 时间对齐（GEDI 日期≈2021-02）+ 增强特征  （测"时间不匹配是否是主因"）
  D. 时间对齐 + 基础特征

若 C 明显高于 B，则主因是时间不匹配 → 突破靠多时相；
若 B 明显高于 A，则主因是特征不足 → 突破靠加特征（红边/纹理）。
"""

import csv

import numpy as np
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import train_test_split

CSV_S2 = "footprints_s2.csv"
CSV_GEDI = "gedi_footprints_alltime.csv"
LON0, LAT0, LON1, LAT1 = 100.0, 24.31, 101.0, 25.0
EPS = 1e-6


def parse_year(name):
    p = name.split("_")[2]
    try:
        return int(p[:4]) + int(p[4:7]) / 365.25
    except (ValueError, IndexError):
        return None


def align_dates():
    """按 footprints_s2 的顺序对齐每个足迹的 GEDI 日期。"""
    dates = []
    for r in csv.DictReader(open(CSV_GEDI, encoding="utf-8")):
        if r["quality_flag"] != "1" or r["degrade_flag"] != "0":
            continue
        la, lo = float(r["lat"]), float(r["lon"])
        if not (LON0 <= lo <= LON1 and LAT0 <= la <= LAT1):
            continue
        dates.append(parse_year(r["granule"]))
    return np.array([d if d is not None else np.nan for d in dates])


def load():
    rows = list(csv.DictReader(open(CSV_S2, encoding="utf-8")))
    b04 = np.array([float(r["B04"]) for r in rows])
    b08 = np.array([float(r["B08"]) for r in rows])
    b11 = np.array([float(r["B11"]) for r in rows])
    b12 = np.array([float(r["B12"]) for r in rows])
    y = np.array([float(r["agbd"]) for r in rows])
    return b04, b08, b11, b12, y


def r2(X, y):
    Xtr, Xte, ytr, yte = train_test_split(X, y, test_size=0.2, random_state=42)
    rf = RandomForestRegressor(n_estimators=150, min_samples_leaf=5, n_jobs=-1, random_state=42)
    rf.fit(Xtr, ytr)
    p = rf.predict(Xte)
    return 1 - ((yte - p) ** 2).sum() / ((yte - yte.mean()) ** 2).sum()


def main():
    b04, b08, b11, b12, y = load()
    dates = align_dates()
    n = len(y)
    print(f"足迹 {n}，日期范围 {np.nanmin(dates):.2f} ~ {np.nanmax(dates):.2f}")

    base = np.column_stack([b04, b08, b11, b12])
    ndvi = (b08 - b04) / (b08 + b04 + EPS)
    savi = 1.5 * (b08 - b04) / (b08 + b04 + 0.5)
    ndii = (b08 - b11) / (b08 + b11 + EPS)
    nbr = (b08 - b12) / (b08 + b12 + EPS)
    rvi = b08 / (b04 + EPS)
    swir = b11 / (b12 + EPS)
    aug = np.column_stack([base, ndvi, savi, ndii, nbr, rvi, swir])

    # 时间对齐：GEDI 日期在 2020-09 ~ 2021-05（邻近 S2 的 2021-02）
    tm = (dates >= 2020.75) & (dates <= 2021.42)
    print(f"时间对齐子集（2020-09~2021-05）：{tm.sum()} 个足迹\n")

    print("=== R² 诊断（80/20 划分，random_state=42）===")
    print(f"A 全部 + 基础 4 波段        R² = {r2(base, y):.3f}")
    print(f"B 全部 + 增强(4波段+6指数)  R² = {r2(aug, y):.3f}")
    print(f"D 时间对齐 + 基础           R² = {r2(base[tm], y[tm]):.3f}")
    print(f"C 时间对齐 + 增强           R² = {r2(aug[tm], y[tm]):.3f}")

    print("\n=== 时间偏移全景（增强特征，按 GEDI 年份）===")
    yr = np.floor(dates)
    for yy in range(2019, 2024):
        m = (yr == yy) & ~np.isnan(dates)
        if m.sum() > 500:
            print(f"  {yy} 年（{m.sum()} 个）：R² = {r2(aug[m], y[m]):.3f}")


if __name__ == "__main__":
    main()
