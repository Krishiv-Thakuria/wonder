"""Check additional DECam nights against completed fits without changing their states."""
from decam_angulargravity import *
from sky import basis
from decam_angularunused import key
base=ROOT/'angular'/'single'/'stitch'/key/'bright'
def predict_visits(p,ex,name='first'):
    dest=p/name
    q=pd.read_csv(dest/'orbits.csv')
    x=pd.read_csv(p/'motion.csv')
    s=pd.read_csv(p/'family.csv')
    y=timed(pd.read_csv(dest/'measure.csv.gz'),ex)
    z=pd.read_csv(p/'visits.csv')
    z['mid']=z.mjd+z.exptime/172800.
    z['limitV']=z.depth95+z['filter'].str.lower().map({'g':-.43,'r':.3,'i':.54,'z':.68,'vr':.1})
    frames=[]
    for j,r in q.iterrows():
        if (ROOT/'halt').exists():raise SystemExit
        d=pd.concat([x,y[y.objectid.isin([r.seed,r.other])]],ignore_index=True)
        assert len(d)==r.n
        a=z[~z.night.isin((d.mjd-.6).astype(int))].copy()
        g=Fit(d.mjd,'W84',d.ra,d.dec,d.sig,epoch=s.epoch.iloc[0],limits=(55000.,62000.)).solve(r[statecols].to_numpy(float))
        if abs(g.rms-r.rms)>.001:raise ValueError('fit changed')
        pos,c,_=g.predict(a.mid.to_numpy(),'W84')
        a['sep']=AS*norm(vec(*pos.T)-vec(a.ra,a.dec))/3600.
        a['pra'],a['pdec']=pos.T
        a['sig']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
        a['i']=j
        a['H']=r.H
        a['peri']=r.q
        a['good']=r.width and r.e<1 and r.err<.7 and r.dV<.7
        a['cov11'],a['cov12'],a['cov22']=c[:,0,0],c[:,0,1],c[:,1,1]
        frames.append(a[a.sep<1.08])
    d=pd.concat(frames,ignore_index=True)
    print('opportunities',len(d),'dates',d.night.nunique(),'solutions',d.i.nunique(),flush=True)
    print(d[d.good].groupby('i').agg({'night':'nunique','expnum':'size','H':'min','peri':'min','sig':'median','limitV':'max'}).round(4).to_string(),flush=True)
    return d
def compare(d,raw):
    frames=[]
    for n,b in d.groupby('night'):
        a=raw[(raw.mjd-.6).astype(int)==n]
        if not len(a):continue
        v=vec(a.ra,a.dec)
        for i,g in b.groupby('i'):
            t=g.mjd.to_numpy()
            dt=abs(a.mjd.to_numpy()[:,None]-t)
            j=dt.argmin(axis=1)
            z=g.iloc[j]
            u=vec(z.pra,z.pdec)
            r=AS*np.einsum('nij,nj->ni',basis(u)[:,:2],v-u)
            gap=norm(r)
            ok=(dt.min(axis=1)<.00009+.74*a.deltamjd.to_numpy())&(gap<25.)
            if not ok.any():continue
            y=z.iloc[ok].copy()
            q=a.iloc[ok]
            y['id']=q.id.to_numpy()
            y['ndet']=q.ndet.to_numpy()
            y['gap']=gap[ok]
            y['ratio']=gap[ok]/np.hypot(.26,y.sig)
            y['flags']=q['flags'].to_numpy()
            frames.append(y)
    if not frames:
        print('no groups within 25 arcsec')
        return pd.DataFrame()
    g=pd.concat(frames).sort_values('ratio')
    for a in [g,g[g.good]]:
        print('matches within 25 arcsec',len(a),'closest',a.gap.min(),'inside three times scale',sum(a.ratio<3),flush=True)
        print(a[['i','good','id','ndet','night','gap','sig','ratio','H','peri']].head(4).round(4).to_string(index=False),flush=True)
    return g
def check(p=base,name='first'):
    dest=p/name
    f=dest/'forecasts.csv.gz'
    if not f.exists():predict_visits(p,all_visits(),name).to_csv(f,index=False)
    d=pd.read_csv(f)
    a=pd.concat([pd.read_csv(g) for g in sorted(p.glob('other-*.csv.gz'))]).drop_duplicates('id')
    print('sample',len(a),'dates',len(set(d.night)&set((a.mjd-.6).astype(int))),flush=True)
    g=compare(d,a)
    if len(g):g.to_csv(dest/'additional.csv',index=False)
if __name__=='__main__':check()
