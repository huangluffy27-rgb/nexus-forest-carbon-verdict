"""用真实 Sentinel-2 预测 + 云覆盖加权，重跑 PPI 闭环。

对比：
  ① label-only（只用足迹 agbd）
  ② 朴素 PPI（真实光谱预测 f + 等权残差）
  ③ 云加权 PPI（权重 ∝ 1/(1-cloud_freq)，校正云遮挡导致的足迹偏倚）

输入：footprints_s2.csv、s2_agb_model.pkl、D:/S2_L2A 光谱
"""

import csv
import pickle
import random
from collections import defaultdict
from pathlib import Path

import numpy as np
import rasterio
from pyproj import Transformer
from sklearn.ensemble import RandomForestRegressor

HERE = Path(__file__).resolve().parent
CSV = HERE / "footprints_s2.csv"
CSV_GEDI = HERE / "gedi_footprints_alltime.csv"
MODEL = HERE / "s2_agb_model.pkl"
S2_DIR = Path("D:/S2_L2A")
SPECTRAL_ID = "S2B_MSIL2A_20210203T034949_R104_T47RPH_20210203T113928"

LON0, LAT0, LON1, LAT1 = 100.0, 24.31, 101.0, 25.0
AREA_KM2 = 111.32 * np.cos(np.radians(24.65)) * 110.57   # 有效 AOI 面积
AREA_HA = AREA_KM2 * 100
N_BOOT = 5000
SEED = 20261205

TRANSFORMER = Transformer.from_crs("EPSG:4326", "EPSG:32647", always_xy=True)


def feat(X):
    b04, b08, b11, b12 = X[:, 0], X[:, 1], X[:, 2], X[:, 3]
    ndvi = (b08 - b04) / (b08 + b04 + 1e-6)
    ndwi = (b08 - b11) / (b08 + b11 + 1e-6)
    nbr = (b08 - b12) / (b08 + b12 + 1e-6)
    return np.column_stack([X, ndvi, ndwi, nbr])


def load_footprints():
    rows = list(csv.DictReader(open(CSV, newline="", encoding="utf-8")))
    X = np.array([[float(r["B04"]), float(r["B08"]), float(r["B11"]), float(r["B12"])]
                  for r in rows])
    y = np.array([float(r["agbd"]) for r in rows])
    cf = np.array([float(r["cloud_freq"]) for r in rows])
    return X, y, cf


def load_tracks():
    """从 gedi CSV 加载轨道号（与 process_s2.py 相同的过滤，顺序一致）。"""
    tracks = []
    with open(CSV_GEDI, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r["quality_flag"] != "1" or r["degrade_flag"] != "0":
                continue
            lat, lon = float(r["lat"]), float(r["lon"])
            if not (LON0 <= lon <= LON1 and LAT0 <= lat <= LAT1):
                continue
            o = -1
            for p in r["granule"].split("_"):
                if p.startswith("O") and p[1:].isdigit():
                    o = int(p[1:])
                    break
            tracks.append(o)
    return tracks


def full_aoi_mean_pred(model, grid_m=100):
    """读 AOI 窗口光谱（重采样到 grid_m），返回全 AOI 平均预测 agbd。"""
    x0, y1 = TRANSFORMER.transform(LON0, LAT1)   # 左上（northing 大）
    x1, y0 = TRANSFORMER.transform(LON1, LAT0)   # 右下（northing 小）
    target_w = max(1, int((x1 - x0) / grid_m))
    target_h = max(1, int((y1 - y0) / grid_m))

    band_grids = {}
    for b in ("B04", "B08", "B11", "B12"):
        p = next(S2_DIR.glob(f"*{SPECTRAL_ID}_{b}.tif"))
        with rasterio.open(p) as src:
            r0, c0 = src.index(x0, y1)
            r1, c1 = src.index(x1, y0)
            win = ((max(0, r0), min(src.height, r1)), (max(0, c0), min(src.width, c1)))
            band_grids[b] = src.read(1, window=win, out_shape=(target_h, target_w))

    X = np.stack([band_grids["B04"].ravel(), band_grids["B08"].ravel(),
                  band_grids["B11"].ravel(), band_grids["B12"].ravel()], axis=1)
    pred = model.predict(feat(X.astype(float)))
    return pred.mean()


def track_boot(vals_by_track, rng):
    ids = sorted(vals_by_track)
    means = [np.mean(vals_by_track[o]) for o in ids]
    ws = [len(vals_by_track[o]) for o in ids]
    m = len(ids)
    out = []
    for _ in range(N_BOOT):
        idx = [rng.randrange(m) for _ in range(m)]
        out.append(sum(ws[i] * means[i] for i in idx) / sum(ws[i] for i in idx))
    return out


def pct(xs, p):
    xs = sorted(xs)
    k = (len(xs) - 1) * p
    lo, hi = int(np.floor(k)), int(np.ceil(k))
    return xs[lo] + (xs[hi] - xs[lo]) * (k - lo)


def main():
    X, y, cloud = load_footprints()
    tracks = load_tracks()
    n = len(y)

    # 按轨道划分训练/校准（70/30），避免训练集泄漏
    unique = sorted(set(t for t in tracks if t != -1))
    rng_split = random.Random(42)
    rng_split.shuffle(unique)
    n_tr = int(len(unique) * 0.7)
    train_tracks = set(unique[:n_tr])
    train_mask = np.array([t in train_tracks for t in tracks])
    cal_mask = ~train_mask

    # 训练模型（只用训练轨道）
    rf = RandomForestRegressor(n_estimators=200, min_samples_leaf=3,
                               n_jobs=-1, random_state=42)
    rf.fit(feat(X[train_mask]), y[train_mask])

    print("===== 真实 Sentinel-2 PPI 闭环（按轨道留出）=====")
    print(f"足迹 {n}，训练轨道 {n_tr}，校准轨道 {len(unique) - n_tr}")
    print(f"真值均值（全部）{y.mean():.1f}，校准集均值 {y[cal_mask].mean():.1f} Mg/ha\n")

    # 全 AOI 预测均值（用训练轨道模型）
    mean_f_all = full_aoi_mean_pred(rf)
    print(f"全 AOI 预测均值 mean_f_all = {mean_f_all:.1f} Mg/ha\n")

    # 校准轨道残差
    y_cal = y[cal_mask]
    f_cal = rf.predict(feat(X[cal_mask]))
    resid_cal = y_cal - f_cal
    tracks_cal = [tracks[i] for i in range(n) if cal_mask[i]]

    by_y = defaultdict(list)
    by_r = defaultdict(list)
    for i in range(len(y_cal)):
        by_y[tracks_cal[i]].append(y_cal[i])
        by_r[tracks_cal[i]].append(resid_cal[i])

    rng = random.Random(SEED)

    # ① label-only（校准轨道）
    boot_y = track_boot(by_y, rng)
    m_l = y_cal.mean()
    lo, hi = pct(boot_y, 0.025), pct(boot_y, 0.975)

    # ② 朴素 PPI
    boot_r = track_boot(by_r, rng)
    m_p = mean_f_all + np.mean(boot_r)
    lo2, hi2 = mean_f_all + pct(boot_r, 0.025), mean_f_all + pct(boot_r, 0.975)

    # ③ 云加权 PPI（权重 ∝ 1/(1-cloud_freq)，云多→权重大）
    cloud_cal = cloud[cal_mask]
    w = 1.0 / (1.0 - cloud_cal + 0.05)
    w = w / w.mean()
    by_w = defaultdict(list)
    for i in range(len(y_cal)):
        by_w[tracks_cal[i]].append((resid_cal[i], w[i]))
    ids = sorted(by_w)
    means_w = [sum(v * ww for v, ww in by_w[o]) / sum(ww for _, ww in by_w[o]) for o in ids]
    ws_w = [sum(ww for _, ww in by_w[o]) for o in ids]
    mw = len(ids)
    boot_w = []
    for _ in range(N_BOOT):
        idx = [rng.randrange(mw) for _ in range(mw)]
        boot_w.append(sum(ws_w[i] * means_w[i] for i in idx) / sum(ws_w[i] for i in idx))
    m_w = mean_f_all + np.mean(boot_w)
    lo3, hi3 = mean_f_all + pct(boot_w, 0.025), mean_f_all + pct(boot_w, 0.975)

    print("—— 区间对比（95%，轨道聚类 bootstrap）——")
    print(f"① 只用标签    均值 {m_l:6.1f}  区间 [{lo:6.1f}, {hi:6.1f}]  相对 ±{(hi-lo)/2/m_l*100:.2f}%")
    print(f"② 朴素 PPI    均值 {m_p:6.1f}  区间 [{lo2:6.1f}, {hi2:6.1f}]  相对 ±{(hi2-lo2)/2/m_p*100:.2f}%")
    print(f"③ 云加权 PPI  均值 {m_w:6.1f}  区间 [{lo3:6.1f}, {hi3:6.1f}]  相对 ±{(hi3-lo3)/2/m_w*100:.2f}%")

    # 签发判据（云加权下界）
    lower = mean_f_all + pct(boot_w, 0.05)
    total_est = m_w * AREA_HA / 1e6
    total_lower = lower * AREA_HA / 1e6
    print(f"\n—— 签发判据（云加权 PPI）——")
    print(f"总量点估计 {total_est:.2f} 百万吨，单边 95% 下界 {total_lower:.2f} 百万吨")


if __name__ == "__main__":
    main()
