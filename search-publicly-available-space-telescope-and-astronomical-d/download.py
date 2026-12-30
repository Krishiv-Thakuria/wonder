"""Download a magnitude-limited sample. Keeps original FITS locally only."""
import time
import sys
import pandas as pd
from common import C, O, fetch
from products import url


def sample():
    data = pd.read_csv(O/"manifest.csv")
    return data[(data.Tmag<=17) & data['product'].notna()].sort_values(["Tmag","sector","tic"])


def lightcurve(name):
    return fetch(C/"lc"/name,url(name),fits=True,interval=.5)


if __name__=="__main__":
    run = sample()
    run.to_csv(O/"sample.csv",index=False)
    print(f"{len(run)} observations, {run.tic.nunique()} TICs")
    t = time.time()
    failed = 0
    for i, row in enumerate(run.itertuples(),1):
        try:
            lightcurve(row.product)
        except Exception as e:
            failed += 1
            print("failed", row.product, str(e), flush=True)
            if failed >= 10:
                raise
        if i==1 or i%25==0:
            print(i, row.sector, row.Tmag, f"{time.time()-t:.1f}s", flush=True)
    if failed:
        sys.exit(f"{failed} products missing. Retry to complete the sample.")
