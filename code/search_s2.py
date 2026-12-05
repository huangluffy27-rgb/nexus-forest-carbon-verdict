"""确定 AOI 覆盖哪些 tile，及各 tile 最低云影像。"""
import requests
from collections import defaultdict

BBOX = [100, 24, 101, 25]
r = requests.post(
    "https://planetarycomputer.microsoft.com/api/stac/v1/search",
    json={"collections": ["sentinel-2-l2a"], "bbox": BBOX,
          "datetime": "2020-11-01/2021-03-31", "limit": 200},
    timeout=60,
)
feats = r.json()["features"]
print(f"命中 {len(feats)} 景")

# 按 tile 分组（正确字段 split[4]），统计 tile 的 bbox 与 AOI 重叠
by_tile = defaultdict(list)
for f in feats:
    tile = f["id"].split("_")[4]           # T47RPH
    bbox = f["bbox"]                       # [minlon, minlat, maxlon, maxlat]
    cc = f["properties"].get("eo:cloud_cover", 999)
    by_tile[tile].append((cc, f["id"], f["properties"]["datetime"], bbox))

print(f"\n覆盖 tile 数：{len(by_tile)}")
for tile in sorted(by_tile):
    items = sorted(by_tile[tile])
    # 取最低云一景的 bbox，算与 AOI 重叠
    cc0, fid, dt, bbox = items[0]
    # 重叠面积（粗略）
    ol = max(0, min(bbox[2], BBOX[2]) - max(bbox[0], BBOX[0])) * \
         max(0, min(bbox[3], BBOX[3]) - max(bbox[1], BBOX[1]))
    print(f"\n{tile}: {len(items)} 景，最低云 {cc0:.1f}% ({dt[:10]})")
    print(f"  tile bbox = [{bbox[0]:.2f},{bbox[1]:.2f},{bbox[2]:.2f},{bbox[3]:.2f}]  与AOI重叠面积≈{ol:.3f}°²")
