"""最小限の非同期TAPクライアント（エラーメッセージが見えるように自前実装）"""
import time, re, io, requests
from astropy.table import Table

def tap_async(query, url="https://gea.esac.esa.int/tap-server/tap", fmt="votable", poll=10, timeout=3600):
    r = requests.post(f"{url}/async", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT=fmt, PHASE="RUN", QUERY=query),
                      allow_redirects=False, timeout=120)
    job = r.headers.get("Location") or re.search(r"<uws:jobId>(.*?)<", r.text).group(1)
    if not job.startswith("http"):
        job = f"{url}/async/{job}"
    t0 = time.time()
    while True:
        ph = requests.get(f"{job}/phase", timeout=60).text.strip()
        if ph in ("COMPLETED", "ERROR", "ABORTED"):
            break
        if time.time() - t0 > timeout:
            raise TimeoutError(job)
        time.sleep(poll)
    if ph != "COMPLETED":
        raise RuntimeError(f"{ph}: {requests.get(f'{job}/error', timeout=60).text[-1500:]}")
    res = requests.get(f"{job}/results/result", timeout=1800)
    res.raise_for_status()
    return Table.read(io.BytesIO(res.content), format="votable")
