"""
批量下载 GEDI L4A v3 全时间窗真实足迹，仅抽取 AOI 内的点，累积成单个 CSV。

与 fetch_gedi.py 的区别：
  - 全时间窗（2019-04 ~ 2023-12）分页拉取全部 granule
  - 每下载一个 granule 立即解析 → 只留 AOI 内的足迹 → 追加进 CSV → 删掉 h5 释放磁盘
  - 断点续传：已完成 granule 名记录在 batch_progress.txt，重跑自动跳过

用法（PowerShell）：
    $env:EARTHDATA_TOKEN = "<token>"
    python batch_fetch_gedi.py --check
    python batch_fetch_gedi.py --bbox 100,24,101,25 --start 2019-04-01 --end 2023-12-31
    python batch_fetch_gedi.py --limit 3     # 只处理前 3 个，做快速冒烟测试
"""

import argparse
import csv
import gzip
import os
import sys
import time
from pathlib import Path

import h5py
import requests

CMR = "https://cmr.earthdata.nasa.gov/search/granules.json"
SHORT_NAME = "GEDI_L4A_AGB_Density_V3_2508"
HERE = Path(__file__).resolve().parent
DATA_DIR = Path("D:/GEDI_L4A/data")          # h5 下载临时目录放 D 盘，解析后即删，避免占满 C 盘
OUT_CSV = HERE / "gedi_footprints_alltime.csv"
PROGRESS = HERE / "batch_progress.txt"

BEAMS = [f"BEAM{i:04d}" for i in range(12)]
FIELDS = ["agbd", "agbd_se", "degrade_flag", "sensitivity", "lat_lowestmode", "lon_lowestmode"]
QF_KEYS = ("l4a_quality_flag_rel3", "quality_flag")

# 禁用系统代理：本机代理指向 127.0.0.1:10808，工具未启动时 requests 会走代理导致下载全部失败
SESSION = requests.Session()
SESSION.trust_env = False


def get_token():
    tok = os.environ.get("EARTHDATA_TOKEN", "").strip()
    if not tok:
        sys.exit("未找到 EARTHDATA_TOKEN 环境变量。请先生成 token 并 setx。")
    return tok


def cmr_search(bbox, start, end):
    """分页拉取全部 granule，返回 [(granule_name, download_url), ...]"""
    items, page, hits = [], 1, None
    while True:
        r = SESSION.get(CMR, params={
            "short_name": SHORT_NAME,
            "bounding_box": bbox,
            "temporal": f"{start}T00:00:00Z,{end}T23:59:59Z",
            "page_size": 2000,
            "page_num": page,
        }, timeout=120)
        r.raise_for_status()
        if hits is None:
            hits = int(r.headers.get("CMR-Hits", 0))
        entries = r.json().get("feed", {}).get("entry", [])
        if not entries:
            break
        for g in entries:
            for link in g.get("links", []):
                href = link.get("href", "")
                if href.endswith(".h5") and href.startswith("http"):
                    items.append((g.get("title", href.split("/")[-1]), href))
                    break
        if page * 2000 >= hits:
            break
        page += 1
    return items


def orbit_of(name):
    """从 granule 名提取轨道号：GEDI04_A_..._O06422_... -> 6422"""
    for part in name.split("_"):
        if part.startswith("O") and part[1:].isdigit():
            return int(part[1:])
    return None


def check_access(items, token):
    if not items:
        sys.exit("CMR 没查到 granule，检查 bbox / 时间窗。")
    title, url = items[0]
    r = SESSION.get(url, headers={"Authorization": f"Bearer {token}"},
                    allow_redirects=False, timeout=60)
    print(f"检查首个 granule: {title}")
    print(f"  HTTP {r.status_code}")
    if r.status_code in (200, 303):
        print("  ✅ token 可用（303 = 跳到 CloudFront 签名链接）")
    else:
        loc = r.headers.get("location", "")
        if loc:
            print(f"  跳转: {loc[:120]}...")
        print("  ❌ 该主机不接受 Bearer token")


def download(url, token, dest, max_retry=3):
    """下载单个 granule，自动处理 CloudFront gzip，失败重试。"""
    for attempt in range(1, max_retry + 1):
        try:
            with SESSION.get(url, headers={"Authorization": f"Bearer {token}"},
                             stream=True, timeout=(60, 300)) as r:
                if r.status_code != 200:
                    raise RuntimeError(f"HTTP {r.status_code}")
                with open(dest, "wb") as f:
                    for chunk in r.iter_content(chunk_size=1 << 20):
                        f.write(chunk)
            # CloudFront 可能返回 gzip 包裹的字节
            with open(dest, "rb") as f:
                magic = f.read(2)
            if magic == b"\x1f\x8b":
                dest.write_bytes(gzip.decompress(dest.read_bytes()))
            return dest
        except Exception as e:
            print(f"    下载失败（第 {attempt}/{max_retry} 次）: {e}", flush=True)
            if dest.exists():
                dest.unlink()
            if attempt < max_retry:
                time.sleep(5 * attempt)
            else:
                raise


def parse_aoi(path, bbox):
    """解析 h5，只返回落在 bbox 内的足迹行（不含质量过滤，保留 flags）。"""
    lon0, lat0, lon1, lat1 = bbox
    rows = []
    with h5py.File(path, "r") as f:
        for beam in BEAMS:
            if beam not in f:
                continue
            g = f[beam]
            try:
                lat = g["lat_lowestmode"][()]
                lon = g["lon_lowestmode"][()]
                agbd = g["agbd"][()]
                agbd_se = g["agbd_se"][()]
                degrade = g["degrade_flag"][()]
                sens = g["sensitivity"][()]
            except KeyError:
                continue
            qf_key = next((k for k in QF_KEYS if k in g), None)
            if qf_key is None:
                continue
            qf = g[qf_key][()]
            mask = (lon >= lon0) & (lon <= lon1) & (lat >= lat0) & (lat <= lat1)
            idx = mask.nonzero()[0]
            name = path.name
            for i in idx:
                rows.append((name, beam, float(lat[i]), float(lon[i]),
                             float(agbd[i]), float(agbd_se[i]),
                             int(qf[i]), int(degrade[i]), float(sens[i])))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bbox", default="100,24,101,25", help="min_lon,min_lat,max_lon,max_lat")
    ap.add_argument("--start", default="2019-04-01")
    ap.add_argument("--end", default="2023-12-31")
    ap.add_argument("--limit", type=int, default=0, help="只处理前 N 个（0=全部）")
    ap.add_argument("--check", action="store_true", help="只查 CMR 命中数与访问权限")
    args = ap.parse_args()

    bbox = tuple(float(x) for x in args.bbox.split(","))
    token = get_token()
    items = cmr_search(args.bbox, args.start, args.end)
    print(f"CMR 命中 {len(items)} 个 granule（bbox={args.bbox}, {args.start}~{args.end}）", flush=True)
    if args.check:
        check_access(items, token)
        return

    if args.limit:
        items = items[:args.limit]
        print(f"仅处理前 {len(items)} 个（--limit）", flush=True)

    done = set()
    if PROGRESS.exists():
        done = set(PROGRESS.read_text(encoding="utf-8").splitlines())
    todo = [(n, u) for n, u in items if n not in done]
    print(f"已完成 {len(done)}，待处理 {len(todo)}", flush=True)

    DATA_DIR.mkdir(exist_ok=True)
    csv_exists = OUT_CSV.exists()

    # 计数器（跨续传也能从现有 CSV 重建，但这里只累计本次新增）
    total_rows = 0
    qualified = 0
    orbits = {}

    fh = open(OUT_CSV, "a", newline="", encoding="utf-8")
    w = csv.writer(fh)
    if not csv_exists:
        w.writerow(["granule", "beam", "lat", "lon", "agbd", "agbd_se",
                    "quality_flag", "degrade_flag", "sensitivity"])
        fh.flush()

    prog = open(PROGRESS, "a", encoding="utf-8")

    t0 = time.time()
    for k, (name, url) in enumerate(todo, 1):
        dest = DATA_DIR / url.split("/")[-1]
        try:
            download(url, token, dest)
            rows = parse_aoi(dest, bbox)
            w.writerows(rows)
            fh.flush()
            prog.write(name + "\n")
            prog.flush()
            dest.unlink(missing_ok=True)

            q = sum(1 for r in rows if r[6] == 1 and r[7] == 0)
            orb = orbit_of(name)
            orbits[orb] = orbits.get(orb, 0) + q
            total_rows += len(rows)
            qualified += q

            elapsed = time.time() - t0
            speed = k / elapsed * 60  # granule/分钟
            eta = (len(todo) - k) / speed if speed > 0 else 0
            print(f"[{k}/{len(todo)}] {name}  AOI足迹={len(rows)} 合格={q}  "
                  f"轨道={orb}  累计合格={qualified}  速度={speed:.2f}/min  剩余≈{eta:.0f}min",
                  flush=True)
        except Exception as e:
            print(f"[{k}/{len(todo)}] {name} 失败，跳过：{e}", flush=True)
            if dest.exists():
                dest.unlink(missing_ok=True)

    fh.close()
    prog.close()

    print("\n===== 汇总 =====", flush=True)
    print(f"本次新增足迹行 {total_rows}，合格 {qualified} "
          f"({qualified / total_rows * 100:.1f}%)" if total_rows else "无数据", flush=True)
    print(f"涉及轨道号 {len(orbits)} 条", flush=True)
    for orb in sorted(orbits, key=lambda x: (x is None, x or 0))[:20]:
        print(f"  轨道 {orb}: 合格 {orbits[orb]}", flush=True)
    print(f"CSV: {OUT_CSV}", flush=True)


if __name__ == "__main__":
    main()
