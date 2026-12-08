# 本地代理下载 GEO 补充文件脚本（2026-08-11，路径已迁移 2026-08-12）
# 用途：服务器直连 NCBI 白天限速 ~12KB/s，本地代理 6-18MB/s；下载后本地处理再上传服务器
# 代理地址：127.0.0.1:7897（用户代理软件，随系统代理启用）
# 输出路径：data/objects/ 与 data/raw/（项目相对路径，勿写回 D 盘）

import urllib.request, time, os

PROXY = "http://127.0.0.1:7897"

# 项目根目录（脚本所在目录的上一级）
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)  # scripts/server_setup -> 项目根

def out_path(subdir, name):
    d = os.path.join(ROOT, subdir)
    os.makedirs(d, exist_ok=True)
    return os.path.join(d, name)

def download(url, out_path):
    proxy = urllib.request.ProxyHandler({'http': PROXY, 'https': PROXY})
    opener = urllib.request.build_opener(proxy)
    t0 = time.time()
    r = opener.open(url, timeout=300)
    CHUNK = 8 * 1024 * 1024
    done = 0
    with open(out_path, 'wb') as f:
        while True:
            d = r.read(CHUNK)
            if not d:
                break
            f.write(d)
            done += len(d)
            if done % (256 * 1024 * 1024) < CHUNK:
                print(f"{done/1e9:.2f} GB, {done/1e6/(time.time()-t0):.1f} MB/s")
    dt = time.time() - t0
    print(f"TOTAL: {done/1e9:.2f} GB in {dt/60:.1f} min -> {done/1e6/dt:.1f} MB/s")

if __name__ == "__main__":
    jobs = [
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE314nnn/GSE314596/suppl/GSE314596_integrated_annotated.rds",
         out_path("data/objects", "GSE314596_integrated_annotated.rds")),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE218nnn/GSE218166/suppl/GSE218166_RAW.tar",
         out_path("data/raw", "GSE218166_RAW.tar")),
    ]
    for url, out in jobs:
        if os.path.exists(out):
            print("skip (exists):", out)
            continue
        print("downloading:", url)
        download(url, out)
