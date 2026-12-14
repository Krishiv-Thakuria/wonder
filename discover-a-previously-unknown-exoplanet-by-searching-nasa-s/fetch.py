import glob
import os, requests, concurrent.futures as cf


def fetch(url):
    name = url.split("/")[-1]
    if os.path.exists(name):
        return
    try:
        r = requests.get(url, timeout=45)
        if r.content.startswith(b"SIMPLE"):
            open(name, "wb").write(r.content)
        else:
            print(name, r.status_code, r.text[:50])
    except Exception as e:
        print(e)


if __name__ == "__main__":
    from screen import cands

    targets = set(cands[:25])
    urls = [
        l.split()[-1]
        for f in glob.glob("lc[0-9]*")
        for l in open(f)
        if l.startswith("curl") and str(int(l.split("-s0")[1].split("-")[1])) in targets
    ]
    print(len(urls), flush=True)
    with cf.ThreadPoolExecutor(4) as pool:
        list(pool.map(fetch, urls))
