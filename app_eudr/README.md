# 林证 ForestProof —— EUDR 供应链毁林核验 MVP

给中国对欧出口企业（木制品、家具、纸、橡胶）和第三方核查机构用的地块级核验工具：
上传供应商地块（CSV），自动判断 2020 年后是否发生森林损失，输出风险分级、损失面积和可下载的证据包。

![截图](screenshot.jpg)

## 启动

```powershell
cd C:\Users\luffy\Documents\trae_projects\neXus_Hackathon
python -m uvicorn app_eudr.server:app --port 8100
# 浏览器打开 http://localhost:8100
```

首次核验某个 10°×10° 瓦片会自动下载 Hansen 图层到 `D:/S2_L2A/EUDRI_tiles/`（约 100MB/图层，30–90 秒），之后毫秒级。可用环境变量 `EUDDR_CACHE` 改缓存目录。

## 输入

CSV，表头：

```csv
plot_id,lat,lon,radius_m,commodity
P001,24.479375,100.919625,50,rubber
```

- `radius_m` 默认 50（约 0.79 ha）；MVP 用"中心点 + 半径"近似地块多边形。
- 单次最多 200 块；也内置"载入示例"（云南 8 块，含 5 块真实损失点）。

## 判定规则（MVP）

| 项 | 规则 |
|---|---|
| 数据 | Hansen GFC-2024 v1.12，30 m |
| 截止日 | 2020-12-31；`lossyear >= 21` 计入 |
| 森林 | `treecover2000 >= 10%`（FAO 下限） |
| 高风险 | 地块圆内检出 2021 年后森林损失 |
| 中风险 | 地块外 50 m 缓冲带内有损失 |
| 低风险 | 2020 年为森林，且未检出损失 |
| 不适用 | 2020 年基线非森林（需人工复核） |
| 缺口 | 瓦片外/读取失败 |

输出每块：风险、2020 森林比例、地块内损失 ha、缓冲带损失 ha、损失年份、瓦片号、理由。

## API

- `GET /api/health`
- `POST /api/assess`，body：

```json
{"plots":[{"id":"P001","lat":24.47,"lon":100.91,"radius_m":50,"commodity":"rubber"}]}
```

返回 `summary` + `results`。

## 文件

- `server.py`：FastAPI 后端（瓦片定位、窗口读取、风险规则、缓存）
- `static/index.html`：Leaflet 地图 + 上传 + 结果表 + CSV/报告导出
- 缓存：`D:/S2_L2A/EUDRI_tiles/`（不入库）

## 已知边界

1. Hansen 是 30 m 年度损失，单像素会造成地块内误报/漏报；不是 EUDR 合规的充分证据。
2. 未接入保护地、原住民土地、合法采伐许可、供应链追溯。
3. 点+半径是对地块多边形的近似；正式版需支持 KML/GeoJSON/Shapefile 多边形。
4. 地块靠近 10° 瓦片边界时，圆可能跨瓦片，MVP 只读中心点所在瓦片。
5. 结果用于初筛；正式尽调声明仍需人工复核与文件证据。

## 下一步（按优先级）

1. 多边形上传（GeoJSON/KML）与面积/交叠精确计算
2. WDPA 保护地 + 关键生物多样性区域叠加
3. Sentinel-2 近 12 个月损失确认（Hansen 年度滞后）
4. 供应商门户：批次、文件上传、审计日志、买家共享链接
5. 报告模板对齐 EUDR 附件 II 信息要求
