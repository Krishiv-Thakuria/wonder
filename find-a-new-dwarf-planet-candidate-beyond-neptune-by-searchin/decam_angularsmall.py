"""Reduce query cost by searching the cores of fields ordered by revisit depth."""
from decam_angularplan import *
def cores(start,stop,r=1.38):
    d=plan()
    failed=0
    for i,q in d.iloc[start:stop].iterrows():
        if (ROOT/'halt').exists() or (work/'stop').exists():return
        if (work/f'{1000+i:04d}'/'raw.csv.gz').exists():continue
        if sum(x.stat().st_size for x in work.glob('*/raw.csv.gz'))>125e6:return
        try:
            field(1000+i,q.ra,q.dec,r)
            failed=0
        except (ValueError,requests.RequestException) as e:
            print('field error',i,str(e)[:150],flush=True)
            if getattr(getattr(e,'response',None),'status_code',None) in (401,403,429):return
            failed+=1
            if failed>=3:return
        time.sleep(93+failed*55)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('start',type=int)
    p.add_argument('stop',type=int)
    a=p.parse_args()
    cores(a.start,a.stop)
