"""
从 ORNL DAAC 拉取 GEDI L4A 足迹并导出 CSV（供 PPI 估计使用）。

用法（PowerShell）：
    $env:EARTHDATA_TOKEN = "<你的 EDL token>"
    python fetch_gedi.py --check
    python fetch_gedi.py --bbox 100,24,101,25 --start 2020-01-01 --end 2020-02-01 --max 3

若 --check 返回 302/401，说明该主机不接受 Bearer token，请改为在
Earthdata Search 手动下载 2-3 个 .h5 放进 data/ 目录，再用 --local 解析：
    python fetch_gedi.py --local
"""

import argparse
import csv
import gzip
import io
import os
import sys
from pathlib import Path

import h5py
import numpy as np
import requests

CMR = "https://cmr.earthdata.nasa.gov/search/granules.json"
SHORT_NAME = "GEDI_L4A_AGB_Density_V3_2508"
HERE = Path(__file__).resolve().parent
DATA_DIR = HERE / "data"
OUT_CSV = HERE / "gedi_footprints.csv"

BEAMS = [f"BEAM{i:04d}" for i in range(12)]
FIELDS = [
    "agbd",
    "agbd_se",
    "degrade_flag",
    "sensitivity",
    "lat_lowestmode",
    "lon_lowestmode",
]
# v3 改名：质量标志字段由 quality_flag 变为 l4a_quality_flag_rel3
QF_KEYS = ("l4a_quality_flag_rel3", "quality_flag")


def get_token():
    tok = os.environ.get("EARTHDATA_TOKEN", "").strip()
    if not tok:
        sys.exit("未找到 EARTHDATA_TOKEN 环境变量。请先生成 token 并 setx。")
    return tok


def cmr_search(bbox, start, end, page_size):
    params = {
        "short_name": SHORT_NAME,
        "bounding_box": bbox,
        "temporal": f"{start}T00:00:00Z,{end}T23:59:59Z",
        "page_size": page_size,
    }
    r = requests.get(CMR, params=params, timeout=60)
    r.raise_for_status()
    items = []
    for g in r.json()["feed"]["entry"]:
        for link in g.get("links", []):
            href = link.get("href", "")
            if href.endswith(".h5") and href.startswith("http"):
                items.append((g.get("title", "granule"), href))
                break
    return items


def check_access(items, token):
    if not items:
        sys.exit("CMR 没查到 granule，检查 bbox / 时间窗。")
    title, url = items[0]
    r = requests.get(url, headers={"Authorization": f"Bearer {token}"},
                     allow_redirects=False, timeout=60)
    print(f"检查 granule: {title}")
    print(f"  HTTP {r.status_code}")
    if r.status_code in (200, 303):
        print("  ✅ token 可用（303 = 跳到 CloudFront 签名链接），可直接 --max N 下载")
        return True
    loc = r.headers.get("location", "")
    if loc:
        print(f"  跳转: {loc[:120]}...")
    print("  ❌ 该主机不接受 Bearer token")
    print("  改用：Earthdata Search 手动下载 2-3 个 .h5 到 data/，再跑 --local")
    return False


def download(items, token, max_n):
    DATA_DIR.mkdir(exist_ok=True)
    saved = []
    for title, url in items[:max_n]:
        out = DATA_DIR / url.split("/")[-1]
        if out.exists() and out.stat().st_size > 0:
            print(f"已存在，跳过：{out.name}")
            saved.append(out)
            continue
        print(f"下载 {title} ...", flush=True)
        with requests.get(url, headers={"Authorization": f"Bearer {token}"},
                          stream=True, timeout=300) as r:
            if r.status_code != 200:
                print(f"  失败 HTTP {r.status_code}，跳过")
                continue
            total = int(r.headers.get("Content-Length", 0))
            with open(out, "wb") as f:
                for chunk in r.iter_content(chunk_size=1 << 20):
                    f.write(chunk)
        # CloudFront 可能返回 gzip 内容
        with open(out, "rb") as f:
            magic = f.read(2)
        if magic == b"\x1f\x8b":
            raw = gzip.decompress(out.read_bytes())
            out.write_bytes(raw)
        print(f"  完成 {out.stat().st_size / 1e6:.1f} MB")
        saved.append(out)
    return saved


def parse_file(path):
    rows = []
    with h5py.File(path, "r") as f:
        for beam in BEAMS:
            if beam not in f:
                continue
            g = f[beam]
            arrays = {}
            try:
                for k in FIELDS:
                    arrays[k] = g[k][()]
            except KeyError:
                continue
            qf_key = next((k for k in QF_KEYS if k in g), None)
            if qf_key is None:
                continue
            arrays["quality_flag"] = g[qf_key][()]
            n = len(arrays["agbd"])
            for i in range(n):
                rows.append((
                    path.name, beam,
                    float(arrays["lat_lowestmode"][i]),
                    float(arrays["lon_lowestmode"][i]),
                    float(arrays["agbd"][i]),
                    float(arrays["agbd_se"][i]),
                    int(arrays["quality_flag"][i]),
                    int(arrays["degrade_flag"][i]),
                    float(arrays["sensitivity"][i]),
                ))
    return rows


def summarize(rows):
    if not rows:
        print("没有足迹。")
        return
    agbd = np.array([r[4] for r in rows])
    q = np.array([r[6] for r in rows])
    d = np.array([r[7] for r in rows])
    valid = (q == 1) & (d == 0)
    print(f"\n足迹总数        {len(rows)}")
    print(f"质量合格        {valid.sum()} ({valid.mean()*100:.1f}%)")
    print(f"agbd 均值       {agbd[valid].mean():.1f} Mg/ha")
    print(f"agbd 标准差     {agbd[valid].std():.1f}")
    print(f"agbd 范围       {agbd[valid].min():.1f} – {agbd[valid].max():.1f}")
    print(f"平均 agbd_se    {np.array([r[5] for r in rows])[valid].mean():.2f}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bbox", default="100,24,101,25", help="min_lon,min_lat,max_lon,max_lat")
    ap.add_argument("--start", default="2020-01-01")
    ap.add_argument("--end", default="2020-02-01")
    ap.add_argument("--max", type=int, default=3, help="最多下载几个 granule")
    ap.add_argument("--check", action="store_true", help="只检查访问权限")
    ap.add_argument("--local", action="store_true", help="跳过下载，解析 data/ 下已有 .h5")
    args = ap.parse_args()

    if args.local:
        files = sorted(DATA_DIR.glob("*.h5"))
        if not files:
            sys.exit(f"{DATA_DIR} 下没有 .h5 文件")
    else:
        token = get_token()
        items = cmr_search(args.bbox, args.start, args.end, args.max)
        print(f"CMR 命中 {len(items)} 个 granule")
        if args.check:
            check_access(items, token)
            return
        files = download(items, token, args.max)

    rows = []
    for p in files:
        print(f"解析 {p.name} ...")
        rows.extend(parse_file(p))
    summarize(rows)

    if rows:
        with open(OUT_CSV, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(["granule", "beam", "lat", "lon", "agbd", "agbd_se",
                        "quality_flag", "degrade_flag", "sensitivity"])
            w.writerows(rows)
        print(f"\n已写出 {OUT_CSV}（{len(rows)} 行）")


if __name__ == "__main__":
    main()
