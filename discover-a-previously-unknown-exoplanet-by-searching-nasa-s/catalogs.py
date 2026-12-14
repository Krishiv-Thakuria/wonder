import requests, concurrent.futures as cf


def get(p):
    k, url = p
    try:
        r = requests.get(url, timeout=60)
        print(k, r.status_code, len(r.content), r.text[:120], flush=True)
        open(k, "wb").write(r.content)
    except Exception as e:
        print(e)


if __name__ == "__main__":
    with cf.ThreadPoolExecutor(4) as pool:
        list(
            pool.map(
                get,
                {
                    "toi.csv": "https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv",
                    "ctoi.csv": "https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv",
                    "ps.csv": "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query=select+tic_id,pl_name,pl_orbper+from+pscomppars&format=csv",
                }.items(),
            )
        )
