"""Refit candidate pairs, including nights missed in the initial high-significance selection."""
from decam_angularpairs import *
from decam_colorid import measure
from canfind_profile import statecols
from known import Catalog
from sky import elements
def extra(w,a,q):
    p=w/'pairs'
    p.mkdir(exist_ok=True)
    keys=set(q['first'])|set(q.second)
    m=None
    if (w/'measure.csv.gz').exists():
        m=pd.read_csv(w/'measure.csv.gz')
        keys-=set(m.objectid)
    if not keys:return m,False
    new=not (p/'measure.csv.gz').exists()
    x=a[a.id.isin(keys)]
    if len(x)>148:
        ids=pd.unique(q[['first','second']].to_numpy().ravel())
        ids=[s for s in ids if s in keys][:148]
        x=x[x.id.isin(ids)]
    if (ROOT/'halt').exists() or (work/'stop').exists():return None,False
    y=measure(x,p)
    if y is None:return None,False
    return pd.concat([m,y],ignore_index=True),new
def verify(w,ex,c):
    a=pd.read_csv(w/'rates.csv.gz')
    if not (w/'pairs.csv').exists():
        q=run(w)
        if q is None:return False
    q=pd.read_csv(w/'pairs.csv')
    m,new=extra(w,a,q)
    if m is None:return True
    m=m[m.exposure.isin(ex.exposure)]
    y=timed(m,ex)
    x=a.set_index('id')
    rows=[]
    for i,r in q.iterrows():
        d=y[y.objectid.isin([r['first'],r.second])]
        if len(d)!=r.n or not d.expnum.is_unique:continue
        b=profile(d,nr=249,nv=15)
        if not len(b):continue
        t=b.iloc[0]
        u=b[b.delta<9]
        name='';dist=np.nan
        if t.chi<max(25.,4*len(d)):
            h=d.iloc[0]
            name,dist=c.near(h.mjd,'W84',h.ra,h.dec,1)[0]
        rows.append(dict(i=i,first=r['first'],second=r.second,n=len(d),days=r.gap,chi=t.chi,rms=t.rms,max=t['max'],H=t.H,r=t.r,
          hmin=u.H.min(),hmax=u.H.max(),lo=u.r.min(),hi=u.r.max(),known=name,near=dist,weak=r.weak,dV=r.dV,
          epoch=t.epoch,**{col:t[col] for col in statecols}))
    if rows:
        x=pd.DataFrame(rows).sort_values('weak',ascending=False)
        x.to_csv(w/'checks.csv',index=False)
        ok=x[x.known!='']
        print('field',w.name,len(q),'tested',len(x),'bound',len(ok),'H<5.8 possible',sum(ok.hmin<5.8),flush=True)
        print(ok[['first','second','days','n','rms','chi','r','hmin','hmax','known','near']].round(3).head(18).to_string(index=False),flush=True)
    return new
def live(minutes=84):
    end=time.monotonic()+minutes*60
    ex=all_visits()
    c=Catalog()
    while True:
        for p in sorted(work.glob('1???/complete')):
            if (ROOT/'halt').exists() or (work/'stop').exists() or time.monotonic()>end:return
            w=p.parent
            if (w/'pairdone').exists():continue
            print('evaluate',w.name,flush=True)
            new=verify(w,ex,c)
            if new and not (w/'pairs'/'measure.csv.gz').exists():return
            (w/'pairdone').touch()
            if new:time.sleep(94)
        if time.monotonic()>end:return
        time.sleep(57)
if __name__=='__main__':live()
