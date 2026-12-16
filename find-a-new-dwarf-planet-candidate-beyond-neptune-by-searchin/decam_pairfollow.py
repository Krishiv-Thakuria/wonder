"""Compare disjoint DECam dates to competing two-night solutions."""
from decam_pairwindows import *
from decam_angularneighbors import query,nsc,write
from decam_colorid import measure
import time
def search(i,choices):
    w=work/str(i)
    dest=w/'pair-anchors'
    dest.mkdir(exist_ok=True)
    paths=[]
    for j in choices:
        p=w/f'pair-{j}'
        y=pd.read_csv(p/'visits.csv')
        x=pd.read_csv(p/'motion.csv')
        d=y[abs(y.mid-x.mjd.mean())<75].copy()
        if not len(d):continue
        d['pad']=d.envelope+4.
        d['pair']=j
        paths.append(d)
    parts=pd.concat(paths)
    # Bound the union of the hypotheses for each epoch, keeping separate
    # intervals for groups with the same first detection.
    q=query(parts)
    raw=dest/('near-'+str(choices[0])+'.csv.gz')
    if not raw.exists():
        if (ROOT/'halt').exists() or (work/'stop').exists():return
        b=nsc(q,timeout=205)
        if not b.startswith(b'id,ra,dec') or b.count(b'\n')>=25000:raise ValueError(b[:98])
        write(raw,b)
    a=pd.read_csv(raw)
    print('entries',len(a),'dates',parts.night.nunique(),flush=True)
    if not len(a):return
    out=[]
    for j,y in parts.groupby('pair'):
        s=pd.read_csv(w/f'pair-{j}'/'family.csv')
        t=abs(a.mjd.to_numpy()[:,None]-y.mjd.to_numpy())
        near=y.iloc[t.argmin(axis=1)]
        mid=a.mjd+near.exptime.to_numpy()/172800.
        ok=t.min(axis=1)<.00010+.76*a.deltamjd
        b=a[ok].copy()
        if not len(b):continue
        u=predict(s[statecols].to_numpy(),tdb(mid[ok].to_numpy())-s.epoch.iloc[0],observer(mid[ok].to_numpy(),'W84'))[0]
        b['sep']=AS*norm(u-vec(b.ra,b.dec)).min(axis=0)
        b['expnum']=near.expnum.to_numpy()[ok]
        b['pair']=j
        print('pair',j,'epochs',y.expnum.nunique(),'nearest',b.sep.min(),'under 1"',sum(b.sep<1.),flush=True)
        print(b.nsmallest(3,'sep')[['id','mjd','ndet','expnum','sep']].round(4).to_string(index=False),flush=True)
        out.append(b)
    if out:pd.concat(out).to_csv(dest/('near-'+str(choices[0])+'.csv'),index=False)
if __name__=='__main__':
    search(1053,[0,1])
    time.sleep(105)
    search(1053,[2,3,4])
