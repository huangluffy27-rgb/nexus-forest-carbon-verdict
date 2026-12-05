"""用 Sentinel-2 光谱训练生物量回归模型（随机森林），评估 R²。

输入：footprints_s2.csv
输出：模型评估 + 保存模型（供全 AOI 预测）
"""

import csv
import pickle
from pathlib import Path

import numpy as np
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import train_test_split

HERE = Path(__file__).resolve().parent
CSV = HERE / "footprints_s2.csv"
MODEL = HERE / "s2_agb_model.pkl"


def load():
    rows = list(csv.DictReader(open(CSV, newline="", encoding="utf-8")))
    data = np.array([[float(r["B04"]), float(r["B08"]), float(r["B11"]),
                      float(r["B12"]), float(r["NDVI"])] for r in rows])
    y = np.array([float(r["agbd"]) for r in rows])
    return data, y, len(rows)


def main():
    X, y, n = load()
    # 追加派生指数
    b04, b08, b11, b12 = X[:, 0], X[:, 1], X[:, 2], X[:, 3]
    ndwi = (b08 - b11) / (b08 + b11 + 1e-6)
    nbr = (b08 - b12) / (b08 + b12 + 1e-6)
    X = np.column_stack([X, ndwi, nbr])   # 7 特征

    Xtr, Xte, ytr, yte = train_test_split(X, y, test_size=0.2, random_state=42)
    print(f"足迹 {n}，训练 {len(Xtr)}，测试 {len(Xte)}")

    rf = RandomForestRegressor(n_estimators=200, max_depth=None,
                               min_samples_leaf=3, n_jobs=-1, random_state=42)
    rf.fit(Xtr, ytr)
    pred = rf.predict(Xte)
    ss_res = ((yte - pred) ** 2).sum()
    ss_tot = ((yte - yte.mean()) ** 2).sum()
    r2 = 1 - ss_res / ss_tot
    rmse = np.sqrt((yte - pred) ** 2).mean()
    bias = (pred - yte).mean()

    print(f"测试集 R² = {r2:.3f}")
    print(f"RMSE = {rmse:.1f} Mg/ha（真值均值 {yte.mean():.1f}，sd {yte.std():.1f}）")
    print(f"预测偏倚 = {bias:+.1f} Mg/ha")

    # 特征重要性
    names = ["B04", "B08", "B11", "B12", "NDVI", "NDWI", "NBR"]
    imp = rf.feature_importances_
    for nm, v in sorted(zip(names, imp), key=lambda t: -t[1]):
        print(f"  {nm}: {v:.3f}")

    with open(MODEL, "wb") as f:
        pickle.dump(rf, f)
    print(f"\n模型已保存 {MODEL}")


if __name__ == "__main__":
    main()
