"""探测 Planetary Computer Sentinel-2 L2A 的数据访问（token + SCL + 波段）。"""
import requests

# 1. SAS token（匿名）
for url in ("https://planetarycomputer.microsoft.com/api/sas/v1/token/sentinel-2-l2a",):
    r = requests.get(url, timeout=30)
    print("token 接口:", r.status_code, r.text[:60])

# 2. 搜索一个 item，看 SCL 和波段 href
r = requests.post(
    "https://planetarycomputer.microsoft.com/api/stac/v1/search",
    json={"collections": ["sentinel-2-l2a"], "bbox": [100, 24, 101, 25],
          "datetime": "2020-06-01/2020-08-31", "limit": 1},
    timeout=30,
)
d = r.json()["features"][0]
print("granule:", d["id"])
print("云覆盖 eo:cloud_cover:", d["properties"].get("eo:cloud_cover"))
for k in ("SCL", "B02", "B03", "B04", "B08", "B11", "B12", "B8A"):
    a = d["assets"].get(k)
    print(f"  {k}: {a['href'][:95] if a else '缺失'}")
