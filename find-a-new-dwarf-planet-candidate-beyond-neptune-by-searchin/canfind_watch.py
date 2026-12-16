"""Retrieve remaining nearby groups for exposure-level astrometry, with bounded batches."""
from canfind_windows import *
def watch(minutes):
    until=time.monotonic()+minutes*60
    while True:
        for w in sorted(folder.glob('window-*')):
            if (ROOT/'halt').exists() or (folder/'stop').exists():return
            p=w/'objects.csv.gz'
            if not p.exists() or (w/'measure.csv.gz').exists():continue
            y=pd.read_csv(p)
            if not len(y) or len(y)>156 or y.ndet.sum()>2200:continue
            print(w.name,len(y),y.ndet.sum(),flush=True)
            z=measure(y,w)
            if z is None:return
            time.sleep(105)
        if time.monotonic()>until:return
        time.sleep(48)
if __name__=='__main__':watch(64)
