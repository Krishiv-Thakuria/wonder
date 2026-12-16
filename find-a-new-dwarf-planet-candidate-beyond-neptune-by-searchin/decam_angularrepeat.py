"""Reconstruct the fitted night, then test full exposure groups on other dates."""
from decam_angularsingle import *
from canfind_profile import statecols
from canfind_span import dates,prior
from canfind_validate import rate
def fit(w,ex,writeout=False):
    row=pd.read_csv(singles/'selected.csv').set_index('id').loc[w.name]
    m=points(work/str(int(row.field)),ex)
    x=m[m.objectid==w.name]
    a=pd.read_csv(w/'measure.csv.gz')
    y=timed(a[a.exposure.isin(ex.exposure)],ex)
    index=ex.set_index('exposure')
    print('anchor',w.name,len(x),'entries',y.objectid.nunique(),'measurements',len(y),flush=True)
    rr=[]
    for key,b in y.groupby('objectid'):
        if len(b)<2 or not b.expnum.is_unique:continue
        t=rate(b,index)
        z=pd.concat([x,b]).sort_values('mjd')
        if not z.expnum.is_unique:continue
        f=profile(z,nr=335,nv=19)
        if not len(f):continue
        q=f[f.delta<9]
        h=q.iloc[0]
        print(key,len(b),'V',round(t['V'],3),'rate',np.round([t['vx'],t['vy'],t['err']],3),'rms chi',np.round([h.rms,h.chi],4),'r H',np.round([q.r.min(),q.r.max(),q.H.min(),q.H.max()],3),flush=True)
        rr.append(dict(key=key,n=len(z),r=h.r,H=h.H,rms=h.rms,chi=h.chi))
        if writeout and h.chi<2.*len(z)+8:
            p=w/key
            p.mkdir(exist_ok=True)
            r=q.iloc[np.linspace(0,len(q)-1,min(len(q),345)).astype(int)]
            z.to_csv(p/'motion.csv',index=False)
            r.to_csv(p/'family.csv',index=False)
            dates(r,ex).to_csv(p/'visits.csv',index=False)
            prior(r,lo=55000.,hi=61450.).to_csv(p/'itf.csv',index=False)
    return pd.DataFrame(rr)
def run():
    ex=all_visits()
    for f in sorted(singles.glob('*/objects.csv.gz')):
        w=f.parent
        if (w/'reviewed').exists():continue
        if (ROOT/'halt').exists() or (work/'stop').exists():return
        d=pd.read_csv(f)
        if len(d)<1 or len(d)>148 or d.ndet.sum()>2000:continue
        fresh=not (w/'measure.csv.gz').exists()
        y=measure(d,w)
        if y is None:return
        result=fit(w,ex,True)
        result.to_csv(w/'results.csv',index=False)
        (w/'reviewed').touch()
        if fresh:time.sleep(83)
if __name__=='__main__':run()
