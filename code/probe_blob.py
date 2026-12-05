"""诊断 MPC blob 下载：拿 token + href，用 requests 直连测试前 3MB。"""
import requests

SAS_URL = "https://planetarycomputer.microsoft.com/api/sas/v1/token/sentinel-2-l2a"
STAC_URL = "https://planetarycomputer.microsoft.com/api/stac/v1/search"

s = requests.Session()
s.trust_env = False

tok = s.get(SAS_URL, timeout=30).json()["token"]
print("token 长度:", len(tok))

r = s.post(STAC_URL, json={"collections": ["sentinel-2-l2a"],
                           "bbox": [100, 24, 101, 25],
                           "datetime": "2021-02-01/2021-02-05", "limit": 1}, timeout=30)
f = r.json()["features"][0]
href = f["assets"]["B02"]["href"]
print("href:", href[:80])

url = href + "?" + tok
print("\n测试下载 B02 前 3MB（requests，trust_env=False）...")
try:
    with s.get(url, stream=True, timeout=(30, 60)) as resp:
        print("HTTP", resp.status_code)
        n = 0
        for c in resp.iter_content(1 << 20):
            n += len(c)
            if n >= 3 * (1 << 20):
                break
        print("读到", n, "字节")
except Exception as e:
    print("失败:", repr(e))
