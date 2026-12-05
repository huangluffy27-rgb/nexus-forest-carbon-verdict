"""方案一验证：把"轨道重叠"当免费复测，扣掉观测噪声能否收窄总量区间？

核心思路（要验证的假设）：
  总量区间宽，是因为"轨道间方差"大。轨道间方差 = 真实空间/时间差异 + 观测噪声。
  如果能用"同格多轨道重复测量"估出观测噪声，扣掉它，区间就能收窄。

  诊断：
  1. 多尺度重复格：同一小格被不同轨道量到的差异有多大
  2. 噪声对"轨道均值方差"的贡献占比（决定校正能收窄多少）
  3. 校正前后区间宽度对比
"""

import csv
from collections import defaultdict

import numpy as np

CSV = "gedi_footprints_alltime.csv"


def orbit_of(name):
    for p in name.split("_"):
        if p.startswith("O") and p[1:].isdigit():
            return int(p[1:])
    return None


rows = []
for r in csv.DictReader(open(CSV, encoding="utf-8")):
    if r["quality_flag"] == "1" and r["degrade_flag"] == "0":
        rows.append((orbit_of(r["granule"]), float(r["lat"]), float(r["lon"]),
                     float(r["agbd"]), float(r["agbd_se"])))

y = np.array([x[3] for x in rows])
se = np.array([x[4] for x in rows])
N = len(y)
print(f"合格足迹 N = {N}，agbd 均值 {y.mean():.1f}，sd {y.std():.1f}")
print(f"单足迹观测噪声 se：均值 {se.mean():.1f}，sqrt(mean(se^2)) = {np.sqrt((se**2).mean()):.1f}\n")

# ---------- 1. 多尺度重复格：跨轨道不一致性 ----------
print("=== 1. 重复格：同一格被多条轨道覆盖时，跨轨道的差异有多大 ===")
print("（这是「表观不一致性」= 观测噪声 + 时间变化 + 微空间变异，是噪声的上界）\n")
for cell_deg in (0.001, 0.002, 0.004):
    cells = defaultdict(lambda: defaultdict(list))   # 格 -> 轨道 -> [agbd]
    for orb, lat, lon, agbd, s in rows:
        key = (int(lat / cell_deg), int(lon / cell_deg))
        cells[key][orb].append(agbd)

    ss = df = n_multi = 0
    ss_within_orbit = df_within = 0
    for key, orbmap in cells.items():
        if len(orbmap) >= 2:
            n_multi += 1
            means = [np.mean(v) for v in orbmap.values()]
            mbar = np.mean(means)
            ss += sum((mm - mbar) ** 2 for mm in means)
            df += len(means) - 1
        # 同轨道内足迹方差（微空间变异）
        for v in orbmap.values():
            if len(v) >= 2:
                ss_within_orbit += np.var(v, ddof=1) * (len(v) - 1)
                df_within += len(v) - 1

    apparent_sd = np.sqrt(ss / df) if df > 0 else 0
    micro_sd = np.sqrt(ss_within_orbit / df_within) if df_within > 0 else 0
    print(f"  格 ~{cell_deg*111000:.0f}m：多轨道格 {n_multi} 个")
    print(f"    跨轨道「表观不一致」sd = {apparent_sd:5.1f} Mg/ha")
    print(f"    同轨道内微空间变异 sd = {micro_sd:5.1f} Mg/ha\n")

# ---------- 2. 噪声对轨道均值方差的贡献 ----------
print("=== 2. 噪声对「轨道均值方差」的贡献（决定校正能收窄多少）===")
by_orbit = defaultdict(list)
for orb, lat, lon, agbd, s in rows:
    by_orbit[orb].append(agbd)
n_per = {o: len(v) for o, v in by_orbit.items()}
orbit_means = np.array([np.mean(v) for v in by_orbit.values()])
n_bar = np.mean(list(n_per.values()))
var_o = orbit_means.var(ddof=1)
sigma2_obs = (se ** 2).mean()
noise_term = sigma2_obs / n_bar          # 每条轨道均值里噪声的方差
print(f"  轨道数 {len(by_orbit)}，每轨道平均 {n_bar:.0f} 个足迹")
print(f"  轨道间方差 Var_o = {var_o:.1f}（sd {np.sqrt(var_o):.1f}）")
print(f"  噪声贡献 sigma_obs²/n_bar = {noise_term:.2f}")
print(f"  → 噪声只占轨道间方差的 {noise_term / var_o * 100:.3f}%\n")

# ---------- 3. 校正前后区间 ----------
print("=== 3. 扣噪声前后，总量区间宽度对比 ===")
ratio = np.sqrt(max(var_o - noise_term, 0) / var_o)
# 原始 95% 半宽 ≈ 1.96 * sqrt(Var_o/m)
sd_boot = np.sqrt(var_o / len(by_orbit))
half_orig = 1.96 * sd_boot
half_corr = half_orig * ratio
m_rel = half_orig / y.mean() * 100
c_rel = half_corr / y.mean() * 100
print(f"  原始区间  ±{m_rel:.2f}%（半宽 {half_orig:.1f} Mg/ha）")
print(f"  扣噪后    ±{c_rel:.2f}%（半宽 {half_corr:.1f} Mg/ha）")
print(f"  → 收窄 {m_rel - c_rel:.2f} 个百分点（{(1-ratio)*100:.1f}%）")

print("\n=== 结论 ===")
print("观测噪声被每条轨道的数百个足迹平均掉了，对总量区间几乎无影响。")
print("把总量区间做窄，靠扣噪声是徒劳的——瓶颈是轨道间的真实异质性。")
