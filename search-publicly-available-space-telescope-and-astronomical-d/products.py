"""Read filenames as data, never execute a download script."""
import re
import time
import pandas as pd
from common import fetch, C, O

LIST = "https://archive.stsci.edu/missions/tess/download_scripts/sector/tesscurl_sector_{}_lc.sh"
BUCKET = "https://stpubdata.s3.amazonaws.com/tess/public/tid/"


def filenames(s):
    p = fetch(C/f"files{s}.txt", LIST.format(s), interval=1)
    names = re.findall(r" -o (tess\d{13}-s%04d-(\d{16})-\d{4}-s_lc.fits) " % s,p.read_text())
    assert len(names)>5000,(s,len(names))
    return {int(t):n for n,t in names}


def url(name):
    _, sec, tic, *_ = name.split("-")
    return BUCKET + sec + "/" + "/".join(tic[i:i+4] for i in range(0,16,4)) + "/" + name


if __name__=="__main__":
    targets=pd.read_csv(O/"targets.csv")
    named=[]
    for sec,d in targets.groupby('sector',sort=True):
        files=filenames(sec)
        named.append(d.assign(product=d.tic.map(files)))
        print(sec,len(files),sum(d.tic.isin(files)),flush=True)
    pd.concat(named).to_csv(O/"manifest.csv",index=False)
