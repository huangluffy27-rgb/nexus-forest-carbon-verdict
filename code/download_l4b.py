"""下载 GEDI L4B V2.1（MU 均值）到 D 盘，支持断点续传。"""
import os
import subprocess
import winreg
from pathlib import Path

DEST = Path("D:/S2_L2A/GEDI_L4B")
BASE = ("https://data.ornldaac.earthdata.nasa.gov/protected/gedi/"
        "GEDI_L4B_Gridded_Biomass_V2_1/data/"
        "GEDI04_B_MW019MW223_02_002_02_R01000M_{}.tif")
k = winreg.OpenKey(winreg.HKEY_CURRENT_USER, r"Environment")
TOK = os.environ.get("EARTHDATA_TOKEN") or winreg.QueryValueEx(k, "EARTHDATA_TOKEN")[0]

DEST.mkdir(parents=True, exist_ok=True)
for var in ("MU",):
    dest = DEST / f"L4B_{var}.tif"
    if dest.exists() and dest.stat().st_size > 1000:
        print(var, "已存在", dest.stat().st_size // 1024 // 1024, "MB")
        continue
    r = subprocess.run(
        ["curl.exe", "-sS", "-L", "-C", "-", "--max-time", "1800",
         "-H", "Authorization: Bearer " + TOK, BASE.format(var), "-o", str(dest),
         "-w", "http=%{http_code} size=%{size_download} speed=%{speed_download}"],
        capture_output=True, text=True)
    print(var, r.stdout[-160:], r.stderr[:200])
