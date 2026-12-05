"""
GEDI 采样支撑诊断（纯元数据，无需 Earthdata 登录）

思路：GEDI L4A 的 granule 多边形就是轨道条带。把研究区内所有 granule 的
轨道条带栅格化，统计每个像元被轨道穿过的次数 —— 这就是"采样支撑"的空间分布。

输出：
  1. 覆盖统计（有多少比例的像元从未被轨道扫过）
  2. 分块密度表（4x4 大区块）
  3. ASCII 密度图
  4. CSV 网格
"""

import csv
import os
import requests

COLLECTION = "C2237824918-ORNL_CLOUD"      # GEDI L4A v2.1
BBOX = (98.0, 21.0, 106.0, 29.0)           # 云南
STEP = 0.05                                # 栅格分辨率（度）
PAGE_SIZE = 2000

CMR = "https://cmr.earthdata.nasa.gov/search/granules.json"


def fetch_granules():
    polys, page, hits = [], 1, None
    while True:
        r = requests.get(CMR, params={
            "collection_concept_id": COLLECTION,
            "bounding_box": ",".join(map(str, BBOX)),
            "page_size": PAGE_SIZE,
            "page_num": page,
        }, timeout=180)
        r.raise_for_status()
        if hits is None:
            hits = int(r.headers.get("CMR-Hits", 0))
        entries = r.json().get("feed", {}).get("entry", [])
        if not entries:
            break
        for e in entries:
            for poly in e.get("polygons", []):
                for s in poly:
                    vals = [float(x) for x in s.split()]
                    # CMR 顺序为 lat lon
                    pts = [(vals[i + 1], vals[i]) for i in range(0, len(vals) - 1, 2)]
                    if pts:
                        polys.append(pts)
        if page * PAGE_SIZE >= hits:
            break
        page += 1
    return polys, hits


def main():
    polys, hits = fetch_granules()
    print(f"CMR 命中 granule: {hits}，解析到轨道多边形: {len(polys)}")

    lon0, lat0, lon1, lat1 = BBOX
    ncol = int(round((lon1 - lon0) / STEP))
    nrow = int(round((lat1 - lat0) / STEP))
    grid = [[0] * ncol for _ in range(nrow)]

    margin = 2.0   # 允许跨边界线段
    seg_total = 0
    for pts in polys:
        for (lo1, la1), (lo2, la2) in zip(pts, pts[1:]):
            if max(lo1, lo2) < lon0 - margin or min(lo1, lo2) > lon1 + margin:
                continue
            if max(la1, la2) < lat0 - margin or min(la1, la2) > lat1 + margin:
                continue
            length = max(abs(lo2 - lo1), abs(la2 - la1))
            n = max(2, int(length / 0.02) + 1)
            for i in range(n):
                t = i / (n - 1)
                lo = lo1 + t * (lo2 - lo1)
                la = la1 + t * (la2 - la1)
                if lon0 <= lo < lon1 and lat0 <= la < lat1:
                    c = int((lo - lon0) / STEP)
                    r = int((la - lat0) / STEP)
                    grid[r][c] += 1
            seg_total += 1

    print(f"参与栅格化的线段: {seg_total}")

    flat = [v for row in grid for v in row]
    total = len(flat)
    zero = sum(1 for v in flat if v == 0)
    print(f"\n像元总数 {total}（{nrow}×{ncol}，分辨率 {STEP}°）")
    print(f"从未被轨道覆盖: {zero} ({zero/total:.1%})")
    for k in (1, 3, 5, 10):
        print(f"覆盖 ≥{k} 次: {sum(1 for v in flat if v >= k)/total:.1%}")
    print(f"单像元覆盖次数 中位数 {sorted(flat)[total//2]}，最大 {max(flat)}")

    # 4x4 大区块密度
    print("\n4×4 区块平均覆盖次数（西北→东南）")
    br, bc = nrow // 4, ncol // 4
    for i in range(4):
        row = []
        for j in range(4):
            blk = [grid[r][c] for r in range(i * br, (i + 1) * br)
                   for c in range(j * bc, (j + 1) * bc)]
            row.append(f"{sum(blk)/len(blk):6.1f}")
        print("  " + " ".join(row))

    # ASCII 图：40x40，按分位数分档
    print("\n覆盖率示意（每块 4×4 像元，# = 高，+ = 中，. = 低，空格 = 无）")
    vals = sorted(flat)
    q1, q2 = vals[int(total * 0.66)], vals[int(total * 0.9)]
    for i in range(0, nrow, 4):
        line = []
        for j in range(0, ncol, 4):
            blk = [grid[r][c] for r in range(i, min(i + 4, nrow))
                   for c in range(j, min(j + 4, ncol))]
            m = sum(blk) / len(blk)
            line.append(" " if m == 0 else "." if m < q1 else "+" if m < q2 else "#")
        print("".join(line))

    # ---- 换算：轨道长度 → 足迹数 → 直接观测面积 ----
    # 每个 granule 多边形含条带两侧，栅格化时一条轨道被计两次，故除以 2
    import math
    lat_mid = (lat0 + lat1) / 2
    cell_km_lon = STEP * 111.32 * math.cos(math.radians(lat_mid))
    cell_km_lat = STEP * 110.57
    cell_km2 = cell_km_lon * cell_km_lat
    chord_km = min(cell_km_lon, cell_km_lat)
    med = sorted(flat)[total // 2]
    tracks = med / 2.0
    track_km_per_km2 = tracks * chord_km / cell_km2
    fp_per_km2 = track_km_per_km2 / 0.06             # 沿轨约 60 m 一个足迹
    sampled_frac = fp_per_km2 * (math.pi * 0.0125 ** 2)   # 25 m 直径足迹
    print("\n—— 换算（量级估计，非精确计数）——")
    print(f"像元尺度: {cell_km_lon:.2f} km × {cell_km_lat:.2f} km = {cell_km2:.1f} km²")
    print(f"中位覆盖 {med} 次 → 实际轨道约 {tracks:.1f} 条")
    print(f"轨道长度密度 ≈ {track_km_per_km2:.2f} km/km²")
    print(f"足迹密度 ≈ {fp_per_km2:.0f} 个/km²")
    print(f"直接观测面积占比 ≈ {sampled_frac:.1%}")
    print("（说明：基于 granule 多边形，含近似与重复计数，仅作量级判断）")

    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "gedi_support_grid.csv")
    with open(out, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh)
        w.writerow(["lat_low"] + [f"{lon0 + (c + 0.5) * STEP:.3f}" for c in range(ncol)])
        for r in range(nrow - 1, -1, -1):
            w.writerow([f"{lat0 + (r + 0.5) * STEP:.3f}"] + grid[r])
    print(f"\n网格已保存：{out}")


if __name__ == "__main__":
    main()
