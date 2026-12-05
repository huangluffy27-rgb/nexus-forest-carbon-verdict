"""下载 Sentinel-2 L2A（T47RPH）光谱波段 + SCL 到 D 盘（Planetary Computer）。

用途：
  - 光谱波段（1 景无云）→ 训练生物量回归模型（任务1）
  - SCL 多时相（12 景）→ 统计云覆盖频率（任务2，协变量偏移加权）

用法：
    python download_s2.py            # 全量下载
    python download_s2.py --limit 1  # 只下 1 景光谱，先验证流程
"""

import argparse
import subprocess
import time
from pathlib import Path

import requests

SAS_URL = "https://planetarycomputer.microsoft.com/api/sas/v1/token/sentinel-2-l2a"
STAC_URL = "https://planetarycomputer.microsoft.com/api/stac/v1/search"
COLLECTION = "sentinel-2-l2a"
TILE = "T47RPH"
BBOX = [100, 24, 101, 25]
SPECTRAL_BANDS = ["B04", "B08", "B11", "B12"]
DATA_DIR = Path("D:/S2_L2A")

# 禁用系统代理（本机代理 127.0.0.1:10808 未启动会拖垮下载）
SESSION = requests.Session()
SESSION.trust_env = False


def get_token():
    r = SESSION.get(SAS_URL, timeout=30)
    r.raise_for_status()
    return r.json()["token"]


def search(start, end, limit=200):
    r = SESSION.post(
        STAC_URL,
        json={"collections": [COLLECTION], "bbox": BBOX,
              "datetime": f"{start}/{end}", "limit": limit},
        timeout=60,
    )
    r.raise_for_status()
    feats = r.json()["features"]
    # 只保留 T47RPH
    return [f for f in feats if f["id"].split("_")[4] == TILE]


def download(href, token, dest, max_retry=500):
    if dest.exists() and dest.stat().st_size > 0:
        return False  # 已完整下载
    part = dest.with_name(dest.name + ".part")
    url = href + ("?" if "?" not in href else "&") + token
    for attempt in range(1, max_retry + 1):
        # 最简 curl + 断点续传：单次最多 120s，超时/失败由外层循环续传
        r = subprocess.run(
            ["curl.exe", "-sS", "-L", "-C", "-",
             "--max-time", "600", "-o", str(part), url],
            capture_output=True,
        )
        if r.returncode == 0 and part.exists() and part.stat().st_size > 0:
            part.rename(dest)
            print(f"    完成 {dest.name[:28]} {dest.stat().st_size/1e6:.1f}MB", flush=True)
            return True
        if attempt % 5 == 1:
            got = part.stat().st_size / 1e6 if part.exists() else 0
            print(f"    {dest.name[:20]} 续传 {got:.0f}MB（第{attempt}次）", flush=True)
        time.sleep(2)
    raise RuntimeError(f"下载失败 {dest.name}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=0, help="只下前 N 景光谱（0=全部）")
    args = ap.parse_args()

    token = get_token()
    DATA_DIR.mkdir(parents=True, exist_ok=True)

    # 1. 选 1 景无云做光谱
    feats = search("2020-11-01", "2021-03-31")
    feats.sort(key=lambda f: f["properties"].get("eo:cloud_cover", 999))
    spectral = feats[0]
    sid = spectral["id"]
    cc = spectral["properties"]["eo:cloud_cover"]
    print(f"光谱景：{sid}  云覆盖 {cc:.2f}%", flush=True)

    bands = SPECTRAL_BANDS + ["SCL"]
    for b in bands:
        a = spectral["assets"][b]
        dest = DATA_DIR / f"{sid}_{b}.tif"
        if download(a["href"], token, dest):
            print(f"  {b}: {dest.stat().st_size/1e6:.1f} MB", flush=True)

    # 2. 12 景 SCL 做云频率（时间均匀采样）
    scl_feats = sorted(feats, key=lambda f: f["properties"]["datetime"])
    n = len(scl_feats)
    idx = [round(i * (n - 1) / 5) for i in range(6)] if n >= 6 else range(n)
    chosen = [scl_feats[i] for i in idx]
    print(f"\nSCL 云频率：选 {len(chosen)} 景（共 {n} 景）", flush=True)
    for f in chosen:
        sid2 = f["id"]
        dt = f["properties"]["datetime"][:10]
        a = f["assets"]["SCL"]
        dest = DATA_DIR / f"{sid2}_SCL.tif"
        ok = download(a["href"], token, dest)
        print(f"  {dt}  {sid2[:35]}  {'新下载' if ok else '已存在'}", flush=True)

    print("\n完成。", flush=True)


if __name__ == "__main__":
    main()
