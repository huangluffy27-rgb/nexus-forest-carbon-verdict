"""
PPI 总量区间最小验证

目的：在"密集 ML 预测 + 稀疏但有空间偏倚的真值样本"结构下，
比较四种估计量对【区域总地上生物量】的 95% 置信区间：覆盖率与宽度。

四种估计量：
  1. label_only    只用稀疏真值 → 区域均值（经典抽样估计）
  2. ml_only       只用密集预测求和（模型直推）
  3. ppi           朴素 PPI：sum(f) + N * mean(y - f | labeled)
  4. w_ppi         加权 PPI：用抽样设计权重 1/p(lat) 修正偏倚

预期：前三种在偏倚采样下覆盖率崩溃，加权 PPI 回到 ~95%。
这就是"GEDI 轨道采样导致朴素 PPI 失效"的可复算证据。
"""

import numpy as np

RNG_SEED = 20261205
H = W = 150                 # 网格 150x150，每格 1 ha
N_CELL = H * W
N_TRIALS = 200
N_LABELED_LIST = [50, 200, 1000, 5000]
NOISE_Y = 15.0              # GEDI 足迹级观测噪声 (Mg/ha)
NOISE_F = 8.0               # 模型残差噪声


def smooth(field, k=5, passes=3):
    """简单可分离箱式平滑，制造空间自相关（保持尺寸不变）。"""
    kernel = np.ones(2 * k + 1) / (2 * k + 1)
    out = field.copy()
    for _ in range(passes):
        for axis in (0, 1):
            out = np.apply_along_axis(lambda m: np.convolve(m, kernel, mode="same"), axis, out)
    return out


def build_world(rng):
    """真值场 + 模型预测场 + 纬度坐标。"""
    lat = np.repeat(np.linspace(0, 1, H)[:, None], W, axis=1)   # 0=南 1=北

    base = smooth(rng.normal(0, 1, (H, W)), k=6, passes=3)
    base = (base - base.mean()) / base.std()
    truth = 120 + 35 * lat + 30 * base + rng.normal(0, 5, (H, W))
    truth = np.clip(truth, 5, None)

    # 模型：系统性低估 + 随纬度变化的偏倚（模拟"北边过度自信"）
    bias = 45.0 * (lat - 0.5)
    pred = 0.75 * truth + 25 + bias + rng.normal(0, NOISE_F, (H, W))

    return truth, pred, lat, base


def sampling_prob(lat, mode):
    """真值样本的空间抽样概率。

    uniform  : 均匀随机（理想情形）
    band     : 像 GEDI 轨道一样集中在窄纬带，北部几乎无样本（支撑不重叠）
    band_mix : 条带为主，但每个纬度保留底概率（保证支撑重叠）
    """
    if mode == "uniform":
        return np.full_like(lat, 1.0 / N_CELL)
    band = np.exp(-((lat - 0.35) ** 2) / (2 * 0.12 ** 2))
    band = band / band.sum()
    if mode == "band":
        return band
    mix = 0.75 * band + 0.25 / N_CELL      # 25% 概率均匀兜底
    return mix / mix.sum()


def ci_normal(estimate, se, z=1.96):
    return estimate - z * se, estimate + z * se


def run_cell(n_labeled, mode, rng):
    truth, pred, lat, _ = build_world(rng)
    p = sampling_prob(lat, mode)
    flat_p = p.ravel()
    idx = rng.choice(N_CELL, size=n_labeled, replace=False, p=flat_p)
    w = 1.0 / flat_p[idx]
    w = w / w.mean()

    y = truth.ravel()[idx] + rng.normal(0, NOISE_Y, n_labeled)
    f_lab = pred.ravel()[idx]

    total_true = truth.sum()
    total_pred = pred.sum()
    resid = y - f_lab

    est = {}
    # 1) 只用标签
    est["label_only"] = (y.mean() * N_CELL, y.std(ddof=1) / np.sqrt(n_labeled) * N_CELL)
    # 2) 只用模型
    est["ml_only"] = (total_pred, 0.0)   # 直推无抽样误差，故区间宽度为 0（典型过度自信）
    # 3) 朴素 PPI
    est["ppi"] = (total_pred + N_CELL * resid.mean(),
                  N_CELL * resid.std(ddof=1) / np.sqrt(n_labeled))
    # 4) 加权 PPI
    rbar = (w * resid).sum() / w.sum()
    se_r = np.sqrt((w ** 2 * (resid - rbar) ** 2).sum()) / w.sum()
    est["w_ppi"] = (total_pred + N_CELL * rbar, N_CELL * se_r)

    out = {}
    for k, (e, se) in est.items():
        lo, hi = ci_normal(e, se)
        out[k] = {
            "cover": lo <= total_true <= hi,
            "width": hi - lo,
            "rel_bias": (e - total_true) / total_true,
        }
    return out, total_true


def main():
    print(f"网格 {H}x{W} = {N_CELL} 格，{N_TRIALS} 次重复，真值噪声 {NOISE_Y}\n")
    rows = []
    for mode in ("uniform", "band", "band_mix"):
        for n in N_LABELED_LIST:
            rng = np.random.default_rng(RNG_SEED + n + {"uniform": 0, "band": 999, "band_mix": 777}[mode])
            acc = {k: {"cover": [], "width": [], "rel_bias": []} for k in
                   ("label_only", "ml_only", "ppi", "w_ppi")}
            total_true = None
            for _ in range(N_TRIALS):
                res, total_true = run_cell(n, mode, rng)
                for k, v in res.items():
                    for m in acc[k]:
                        acc[k][m].append(v[m])
            for k, v in acc.items():
                rows.append({
                    "sampling": mode,
                    "n_labeled": n,
                    "estimator": k,
                    "coverage": np.mean(v["cover"]),
                    "width_rel": np.mean(v["width"]) / total_true,
                    "bias_rel": np.mean(v["rel_bias"]),
                })

    hdr = f"{'采样':<8}{'n':>6}{'估计量':>12}{'覆盖率':>9}{'区间宽度':>11}{'相对偏倚':>11}"
    print(hdr)
    print("-" * len(hdr))
    for r in rows:
        print(f"{r['sampling']:<8}{r['n_labeled']:>6}{r['estimator']:>12}"
              f"{r['coverage']:>8.1%}{r['width_rel']:>10.1%}{r['bias_rel']:>10.1%}")

    import csv, os
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ppi_mvp_results.csv")
    with open(out, "w", newline="", encoding="utf-8-sig") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        wr.writeheader()
        wr.writerows(rows)
    print(f"\n结果已保存：{out}")


if __name__ == "__main__":
    main()
