"""Follow the same set of motions in independent DECam observing seasons."""
from decam_contrast import *
import reflex_mosaic as fetch
def each(num):
    w=bundle/str(num)
    w.mkdir(exist_ok=True)
    fetch.folder=w
    if (w/'scores.csv').exists():return
    if not (w/'plans.csv').exists():
        y=dm.all_visits()
        u=y[y.expnum==num].copy()
        assert len(u)==1
        u['mid']=u.mjd+u.exptime/172800.
        s,d,_=data()
        u.to_csv(w/'exposure.csv',index=False)
        plan(s,d,u).to_csv(w/'plans.csv',index=False)
    if not (w/'chips.npz').exists():
        x=pd.read_csv(w/'exposure.csv')
        rec=next(x.assign(ra0=x.ra,dec0=x.dec).itertuples())
        q=find_archive(w,rec)
        if q is None:return
        raw=fetch.get(rec)
        if raw is None:return
        cut(raw,w,w,q.md5sum)
        from decam_ties import headers
        headers(raw,w)
        raw.unlink()
    checks(w,w).to_csv(w/'scores.csv',index=False)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('numbers',nargs='+',type=int)
    for num in p.parse_args().numbers:
        if (ROOT/'halt').exists() or (bundle/'stop').exists():break
        each(num)
