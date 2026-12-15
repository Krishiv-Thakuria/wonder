"""Test the single-night anchored solutions against all visits in the season and December."""
from rubin_kernel import *
from rubin_followdec import get_full
from sky import AS,vec,basis

def data():
    from rubin_recover import initial
    from rubin_return import query_epoch
    frames=[initial(True),query_epoch(1,61089.,61141.),get(True),get_full(5),get_full(3)]
    frames.extend(pd.read_csv(f) for f in sorted(area.glob('patch-*.csv.gz')))
    return pd.concat(frames,ignore_index=True).drop_duplicates('measurement_id').sort_values('utc').reset_index(drop=True)

def summary(w):
    f=[pd.read_csv(p) for p in sorted(w.glob('*-fits.csv')) if (w/(p.name.split('-')[0]+'-done')).exists()]
    z=pd.concat(f,ignore_index=True)
    print(z.groupby('track').agg(count=('r','size'),n=('n','max'),nights=('nights','max'),r=('r','max'),H=('H','min')).round(3))
    return z

def test(w,n,x):
    p=pd.read_csv(w/f'{n}-fits.csv')
    d=pd.read_csv(w/f'{n}-used.csv.gz')
    days=d.groupby('case').utc.apply(lambda v:tuple(np.unique(v.values.astype(int))))
    keep=(p.H<6.35)|(p.nights>3)|(p.n>=18)
    if n in (1,68):keep=p.nights>=4
    p=p[keep].reset_index(drop=True)
    print('trail',n,'predictions',len(p),'through',int(x.utc.max()),flush=True)
    if not len(p):return
    st=np.ascontiguousarray(p[cols].values)
    epoch=p.epoch.to_numpy()
    hits=[]
    for day,y in x.groupby(x.utc.astype(int)):
        if (ROOT/'halt').exists() or (area/'stop').exists():return
        inside=np.flatnonzero([day not in days.at[k] for k in p.case])
        if not len(inside):continue
        t0=np.median(y.utc)
        o0=observer(np.array([t0]),'X05')
        # Light-time corrected screening. Use a broad cone only as
        # a spatial index. Compare at each true exposure midpoint.
        u=predict(st[inside],(tdb(t0)-epoch[inside])[:,None],o0)[0][:,0]
        tree=cKDTree(vec(y.ra,y.dec))
        wide=5. if day<61300 else 36.
        margin=max(abs(y.utc-t0))*24*7.6+wide
        lists=tree.query_ball_point(u,margin/AS)
        if sum(map(len,lists))==0:continue
        i=np.repeat(inside,list(map(len,lists)))
        j=np.concatenate([c for c in lists if len(c)]).astype(int)
        y0=y.iloc[j]
        accept=abs(y0.V.to_numpy()-p.V.values[i])<1.15
        i,j=i[accept],j[accept]
        if not len(i):continue
        y0=y.iloc[j]
        uu,inv=np.unique(y0.utc,return_inverse=True)
        ot=observer(uu,'X05')[inv]
        t=tdb(uu)[inv]
        b=st[i]
        tau=t-epoch[i]-norm(b[:,:3])/C
        from sky import drift
        for _ in range(3):
            xyz=drift(b,tau)-ot
            tau=t-epoch[i]-norm(xyz)/C
        err=AS*norm(unit(xyz)-vec(y0.ra,y0.dec))
        use=np.flatnonzero(err<wide)
        if len(use):
            z=y0.iloc[use].copy()
            z['miss']=err[use]
            z['case']=p.case.values[i[use]]
            z['track']=n
            hits.append(z)
    if not hits:return
    z=pd.concat(hits,ignore_index=True)
    z.to_csv(w/f'{n}-extra.csv.gz',index=False)
    for flag in [False,True]:
        a=z[(z.utc>=61300)==flag]
        if len(a):
            print('December',flag,'extra',len(a),'inside 1',sum(a.miss<1.),'min',round(min(a.miss),3),
                  'cases',a.case.nunique(),'independent nights',a.groupby('case').utc.apply(lambda t:t.astype(int).nunique()).max(),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--tag',default='optimized1')
    p.add_argument('--minutes',type=float,default=0)
    p.add_argument('--info',action='store_true')
    a=p.parse_args()
    w=area/a.tag
    if a.info:summary(w);raise SystemExit
    x=data()
    print('positions',len(x),'visits',x.visit.nunique(),flush=True)
    end=time.monotonic()+60*a.minutes
    while True:
        for file in sorted(w.glob('*-done')):
            n=int(file.name.split('-')[0])
            flag=w/f'{n}-forecast'
            if flag.exists() or not (w/f'{n}-fits.csv').exists():continue
            if (ROOT/'halt').exists() or (area/'stop').exists():raise SystemExit
            test(w,n,x)
            flag.write_text(str(len(x)))
        if time.monotonic()>=end:break
        time.sleep(45)
