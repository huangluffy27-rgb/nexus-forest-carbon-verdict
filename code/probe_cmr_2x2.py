"""检查"扩轨道"可行性：不同 AOI 大小下，CMR 命中多少 GEDI granule。

背景：当前 1°×1°（100-101, 24-25）全时间窗（2019-04~2023-12）已用 205 granule / 124 轨道。
问：扩到更大 AOI 是否真能增加"扫过同一片林子"的轨道，还是只是换了一片更大的林子？
"""

import requests

S = requests.Session()
S.trust_env = False

cases = [
    ("当前 1°×1°", "100,24,101,25"),
    ("扩到 1°×2°", "100,23,101,25"),
    ("扩到 2°×1°", "99,24,101,25"),
    ("扩到 2°×2°", "99,23,101,25"),
]

print(f"{'范围':<12}{'bbox':<20}{'granule数':>10}")
print("-" * 44)
for name, bbox in cases:
    r = S.get(
        "https://cmr.earthdata.nasa.gov/search/granules.json",
        params={"short_name": "GEDI_L4A_AGB_Density_V3_2508",
                "bounding_box": bbox,
                "temporal": "2019-04-01T00:00:00Z,2023-12-31T23:59:59Z",
                "page_size": 1},
        timeout=90,
    )
    hits = r.headers.get("CMR-Hits", "?")
    print(f"{name:<12}{bbox:<20}{hits:>10}")
