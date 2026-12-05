"""验证一：PPI 区间覆盖率检验 —— 我们的 ±15% 是不是"假窄"？
验证二：三层方差分解 —— 总量区间的不确定性到底来自哪一层？

覆盖率检验设计（cross-fitting）：
  把 101 条轨道随机抽 31 条当"校准集"，其余训练模型；
  反复 R 次，每次算一个 PPI 95% 区间，看它是否盖住"全体足迹均值" mu_ref。
  如果覆盖率 << 95%，说明区间过窄（普通 PPI 在簇相关下失效），不能用。

方差分解：
  总量均值估计的方差 ≈ 轨道间方差 / 轨道数。把它拆成
  轨道间真实异质性 / 轨道内微变异 / 测量误差 三项，看各占多少。
"""

import csv
import random
from collections import defaultdict
from pathlib import Path

import numpy as np
from sklearn.ensemble import RandomForestRegressor

HERE = Path(__file__).resolve().parent
CSV_S2 = HERE / "footprints_s2.csv"
CSV_GEDI = HERE / "gedi_footprints_alltime.csv"

LON0, LAT0, LON1, LAT1 = 100.0, 24.31, 101.0, 25.0
R = 40            # 重复次数
M_CAL = 31        # 每次校准轨道数（对齐实际的 31 条校准轨道）
N_BOOT = 2000
SEED = 20261205


def feat(X):
    b04, b08, b11, b12 = X[:, 0], X[:, 1], X[:, 2], X[:, 3]
    ndvi = (b08 - b04) / (b08 + b04 + 1e-6)
    ndwi = (b08 - b11) / (b08 + b11 + 1e-6)
    nbr = (b08 - b12) / (b08 + b12 + 1e-6)
    return np.column_stack([X, ndvi, ndwi, nbr])


def load_s2():
    rows = list(csv.DictReader(open(CSV_S2, encoding="utf-8")))
    X = np.array([[float(r["B04"]), float(r["B08"]), float(r["B11"]), float(r["B12"])]
                  for r in rows])
    y = np.array([float(r["agbd"]) for r in rows])
    return X, y


def load_tracks():
    tr = []
    for r in csv.DictReader(open(CSV_GEDI, encoding="utf-8")):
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
        tr.append(o)
    return tr


def load_gedi_full():
    """全 1°×1° 合格足迹，用于方差分解（含 agbd_se）。"""
    out = []
    for r in csv.DictReader(open(CSV_GEDI, encoding="utf-8")):
        if r["quality_flag"] != "1" or r["degrade_flag"] != "0":
            continue
        o = -1
        for p in r["granule"].split("_"):
            if p.startswith("O") and p[1:].isdigit():
                o = int(p[1:])
                break
        out.append((o, float(r["agbd"]), float(r["agbd_se"])))
    return out


def track_boot(resid_by_track, rng, B=N_BOOT):
    ids = sorted(resid_by_track)
    means = [np.mean(resid_by_track[o]) for o in ids]
    ws = [len(resid_by_track[o]) for o in ids]
    m = len(ids)
    out = np.empty(B)
    for b in range(B):
        idx = [rng.randrange(m) for _ in range(m)]
        num = sum(ws[i] * means[i] for i in idx)
        den = sum(ws[i] for i in idx)
        out[b] = num / den
    return out


def main():
    X, y = load_s2()
    tracks = load_tracks()
    assert len(X) == len(y) == len(tracks), (len(X), len(y), len(tracks))
    Xf = feat(X)
    mu_ref = y.mean()
    uniq = sorted(set(t for t in tracks if t != -1))
    print(f"覆盖率检验：足迹 {len(y)}，轨道 {len(uniq)}（每次抽 {M_CAL} 条校准），mu_ref={mu_ref:.1f}")

    cover_ppi, cover_lab, widths = [], [], []
    rng = random.Random(SEED)
    for rep in range(R):
        u = uniq.copy()
        rng.shuffle(u)
        cal = set(u[:M_CAL])
        tr_mask = np.array([t not in cal for t in tracks])
        cal_mask = ~tr_mask

        rf = RandomForestRegressor(n_estimators=100, min_samples_leaf=5,
                                   n_jobs=-1, random_state=rep)
        rf.fit(Xf[tr_mask], y[tr_mask])
        f_all = rf.predict(Xf)
        mean_f_all = float(f_all.mean())

        # PPI：残差按轨道聚类
        bt = defaultdict(list)
        for idx in np.where(cal_mask)[0]:
            bt[tracks[idx]].append(float(y[idx] - f_all[idx]))
        boot = track_boot(bt, rng)
        lo = mean_f_all + np.percentile(boot, 2.5)
        hi = mean_f_all + np.percentile(boot, 97.5)
        cover_ppi.append(lo <= mu_ref <= hi)
        widths.append(hi - lo)

        # label-only 对照
        bty = defaultdict(list)
        for idx in np.where(cal_mask)[0]:
            bty[tracks[idx]].append(float(y[idx]))
        booty = track_boot(bty, rng)
        llo = np.percentile(booty, 2.5)
        lhi = np.percentile(booty, 97.5)
        cover_lab.append(llo <= mu_ref <= lhi)

        if (rep + 1) % 10 == 0:
            print(f"  已完成 {rep+1}/{R}，当前 PPI 覆盖率 {np.mean(cover_ppi)*100:.1f}%", flush=True)

    print("\n===== 覆盖率检验结果 =====")
    print(f"PPI 区间覆盖率     : {np.mean(cover_ppi)*100:.1f}%  (名义 95%)")
    print(f"label-only 覆盖率  : {np.mean(cover_lab)*100:.1f}%")
    print(f"PPI 平均区间半宽   : ±{np.mean(widths)/2:.1f} Mg/ha (±{np.mean(widths)/2/mu_ref*100:.1f}%)")
    print(f"结论：覆盖率 {np.mean(cover_ppi)*100:.0f}% "
          f"{'≈95%，区间可信' if np.mean(cover_ppi) >= 0.88 else '明显<95%，区间假窄，需簇稳健修正'}")

    # ---------- 三层方差分解（全 1°×1°，含 agbd_se）----------
    print("\n===== 三层方差分解（全 1°×1°）=====")
    full = load_gedi_full()
    by = defaultdict(list)
    ses = defaultdict(list)
    for o, a, s in full:
        by[o].append(a)
        ses[o].append(s)
    n_bar = np.mean([len(v) for v in by.values()])
    var_o = np.var([np.mean(v) for v in by.values()], ddof=1)
    within_var = np.mean([np.var(v, ddof=1) if len(v) > 1 else 0 for v in by.values()])
    sigma2_meas = np.mean([s ** 2 for v in ses.values() for s in v])

    meas_contrib = sigma2_meas / n_bar
    within_contrib = (within_var - sigma2_meas) / n_bar
    between_contrib = var_o - within_var / n_bar

    print(f"轨道均值方差 Var_o = {var_o:.1f}（这就是总量区间的来源，除以轨道数）")
    print(f"三项对 Var_o 的贡献：")
    print(f"  ① 轨道间真实异质性 {between_contrib:7.1f}  ({between_contrib/var_o*100:5.1f}%)")
    print(f"  ② 轨道内微空间变异 {within_contrib:7.1f}  ({within_contrib/var_o*100:5.1f}%)")
    print(f"  ③ 测量误差         {meas_contrib:7.2f}  ({meas_contrib/var_o*100:5.2f}%)")
    print(f"\n一句话：总量区间 {between_contrib/var_o*100:.1f}% 的不确定性来自"
          f"'样本只有 {len(by)} 条轨道'，而不是噪声。")


if __name__ == "__main__":
    main()
