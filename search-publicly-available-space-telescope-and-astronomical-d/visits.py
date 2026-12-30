"""List visits of a few variable stars outside the 20-sector sample."""
import re
from common import C,fetch
from targets import MIT
from products import filenames
from download import lightcurve
import pandas as pd

def discover(tics):
    results=[]
    for sec in range(1,110):
        path=fetch(C/f's{sec}.csv',MIT.format(sec),interval=1)
        text=path.read_text()
        found=[tic for tic in tics if re.search(r"^\s*"+str(tic)+r"\s*,",text,re.M)]
        if found:
            print(sec,found,flush=True)
            for tic in found:
                results.append(dict(tic=tic,sector=sec))
    d=pd.DataFrame(results)
    d.to_csv(C/'visits.csv',index=False)
    return d


def get_visits(d):
    for sec,visits in d.groupby('sector'):
        files=filenames(sec)
        for tic in visits.tic:
            if tic in files:
                name=files[tic]
                print(tic,sec,name,flush=True)
                lightcurve(name)


if __name__=='__main__':
    d=discover([267166357,267166358,24603397,55650407])
    print(d.groupby('tic').size())
    get_visits(d[d.tic.isin([267166357,267166358])])
