# 森林碳储量签发判据 · Forest Carbon Issuance Verdict

> neXus Hackathon · Track 03 AI for Science（气候与地球科学 / 碳排放）

**我们不生产更漂亮的碳储量图，我们判断一张碳储量图能不能拿去签发碳信用。**

给定一个碳汇项目边界和它申报的减排量，本项目用 NASA GEDI 激光足迹校准 Sentinel-2 影像，给出区域总碳储量的**有效置信区间**，并判定这件事——**能签发 / 不能签发 / 需要补采**。

---

## 1. 要解决的问题

林业碳汇与 REDD+ 项目长期被批评"碳储量估不准、误差不披露"。碳正在从"故事"变成"账单"（CBAM 2026 起按申报排放计费，CCER 重启后造林碳汇是重点方向），但现实是：

- 项目方报一个吨数，不给误差棒，买方无法定价、监管无法核验；
- 用机器学习直推一张图，把预测值当实测值，点估计看似精确、实则没有任何保证。

我们回答的是一个**是非题**，不是一张图：

> 给定这个项目边界和现有 GEDI 数据，能不能以 95% 的把握说"总碳储量的高估不超过 10%"？

---

## 2. 方法：五步闭环

```
支撑诊断(Gate) → 分层加权 PPI(Estimator) → 单边风险控制(Decision) → 稳健性(Stress) → 样本量下界(Design)
```

1. **支撑诊断**：用 GEDI 轨道覆盖判断采样支撑够不够，支撑不足直接判"不能签发"。
2. **PPI（Prediction-Powered Inference）**：用模型给全区域初值，再用稀疏的激光真值做残差校正，得到总量层面的有效区间。
3. **单边判据**：碳信用怕高估不怕低估，用单边 95% 下界判断"真实储量不低于申报值的 90%"。
4. **稳健性**：轨道聚类 bootstrap、leave-one-track-out，确认结论不依赖某一条轨道。
5. **样本量下界**：用 Hoeffding 反推"还差多少个点、该补在哪"。

详见 [`16_方案书_定稿.md`](16_方案书_定稿.md)。

---

## 3. 数据

| 数据 | 来源 | 说明 |
|---|---|---|
| GEDI L4A v3 生物量 | NASA ORNL DAAC（Earthdata 登录，需 `EARTHDATA_TOKEN`） | 2019-04 ~ 2023-12，205 个 granule，1°×1° AOI 内 94 万足迹 |
| Sentinel-2 L2A | Microsoft Planetary Computer（匿名） | tile T47RPH，2021-02 旱季无云景，B04/B08/B11/B12 + SCL 云掩膜 |

---

## 4. 关键结果（真实数据，非合成）

**项目尺度 1°×1°（100–101°E, 24–25°N），全时间窗：**

| 指标 | 数值 | 前提 / 来源 |
|---|---|---|
| 合格足迹 | 5.31 万（5.64%） | 质量过滤 `l4a_quality_flag_rel3==1` 且 `degrade_flag==0` |
| 不同轨道数 | 124 条 | 全时间窗；单月仅 2 条 → 这是区间的关键瓶颈 |
| 直接观测面积 | **0.233%** | 足迹直径 25 m × 合格足迹 / AOI 面积 |
| 只用标签区间 | ±9.41% | 轨道聚类 bootstrap，1°×1° 全 AOI |
| Sentinel-2 模型 | R² = 0.276 | 随机森林，光谱+指数特征 |

**按轨道留出（70 训练 / 31 校准，避免训练泄漏）：**

| 估计量 | 95% 区间 | 相对 |
|---|---|---|
| 只用标签 | [65.6, 130.4] Mg/ha | ±33.11% |
| PPI（真实 Sentinel-2） | [77.6, 105.0] Mg/ha | **±15.17%** |

**结论**：PPI 把区间砍掉 54%。总量单边 95% 下界 **88.03 百万吨**，若项目申报 100 百万吨（需下界 ≥ 90），判 **不能签发，差约 2%** —— 这是产品价值的第一次真实兑现：系统第一次真实地"敢说不"。

---

## 5. 目录结构

```
neXus_Hackathon/
├── README.md                  本文件
├── requirements.txt           依赖
├── 01–13_*.md                 选题调研、方案评估、新颖度检索
├── 14_PPI最小验证结果.md       合成数据验证（方法有效性）
├── 15_GEDI支撑诊断.md          采样支撑诊断（真实数据）
├── 16_方案书_定稿.md           完整方案书
├── 17_PPI真实数据闭环.md       真实 PPI 结果 + 空间偏倚发现
└── code/
    ├── batch_fetch_gedi.py     批量下载 GEDI → CSV（断点续传）
    ├── final_stats.py          全时间窗支撑统计 + 轨道聚类区间
    ├── check_overlap.py        轨道重叠诊断（免费复测点）
    ├── gedi_support.py         GEDI 元数据覆盖诊断
    ├── download_s2.py          下载 Sentinel-2 光谱 + SCL
    ├── process_s2.py           提取足迹光谱值 + 云覆盖频率
    ├── train_s2.py             训练生物量回归模型
    ├── ppi_s2.py               真实 Sentinel-2 + PPI 闭环（按轨道留出）
    ├── ppi_mvp.py / ppi_real.py 合成/网格场验证
    └── （probe_*.py / search_s2.py：数据源探测工具）
```

---

## 6. 复现步骤

```bash
# 1. 安装依赖
pip install -r requirements.txt

# 2. 设置 Earthdata token（GEDI 需登录）
#    Windows: setx EARTHDATA_TOKEN "<你的 token>"
#    Linux/macOS: export EARTHDATA_TOKEN="<你的 token>"

# 3. 下载 GEDI 真实足迹（约 60GB 流量、1–2 小时，断点续传）
python code/batch_fetch_gedi.py --bbox 100,24,101,25 --start 2019-04-01 --end 2023-12-31

# 4. 支撑统计 + 区间
python code/final_stats.py
python code/check_overlap.py

# 5. 下载 Sentinel-2（默认写到 D:/S2_L2A，可在 download_s2.py 顶部改 DATA_DIR）
python code/download_s2.py
python code/process_s2.py     # 提取足迹光谱 + 云频率
python code/train_s2.py       # 训练模型
python code/ppi_s2.py         # PPI 闭环 + 签发判据
```

> 大文件（GEDI 原始 h5、两个全量足迹 CSV、模型 pkl）不入库，按上面步骤重新生成。已入库的 `code/footprints_s2.csv`（3 MB）是提取后的足迹光谱，可直接跑 `train_s2.py` / `ppi_s2.py` 的模型部分。

---

## 7. 诚实边界

1. **GEDI L4A 本身是模型输出**，不是绝对真值；我们估计的是"总量层面的有效区间"，不是逐像素真值。
2. **支撑是瓶颈**：校准轨道 31 条时区间 ±15%，离 10% 签发阈值仍有距离。加样本量无用，要加覆盖面（更多轨道）。
3. **足迹空间偏倚**：高生物量区云多、合格足迹被系统性剔除（详见 `17_PPI真实数据闭环.md`），直接拿足迹均值会低估。
4. **云加权在旱季增量微小**（云频率仅 1.9%），它真正用武之地是雨季/多云数据。
5. 结论是**总量口径**，不是逐像素；签发判据绑定明确时间窗。

---

## 8. 许可 / 致谢

数据来自 NASA GEDI（ORNL DAAC）与 ESA Sentinel-2（Microsoft Planetary Computer），遵循各自开放数据协议。
