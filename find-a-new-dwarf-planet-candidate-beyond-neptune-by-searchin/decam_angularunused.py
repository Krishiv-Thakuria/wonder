"""Test entire unused nights against gravitational solutions from the earlier seasons."""
from decam_angulargravity import *
from sky import basis
key='117812_12300'
def forecasts(w,ex,subdir='long',name='three'):
    p=w/subdir
    dest=p/name
    q=pd.read_csv(dest/'orbits.csv')
    x=pd.read_csv(p/'motion.csv')
    s=pd.read_csv(p/'family.csv')
    y=timed(pd.read_csv(dest/'measure.csv.gz'),ex)
    plan=pd.read_csv(w/'plan.csv')
    a=pd.read_csv(w/'others.csv.gz')
    # Only single detections with precise matches to the exposure log.
    dt=abs(a.mjd.to_numpy()[:,None]-plan.mjd.to_numpy())
    t=plan.iloc[dt.argmin(axis=1)].reset_index(drop=True)
    t['id']=a.id
    t['ora']=a.ra
    t['odec']=a.dec
    t=t[(dt.min(axis=1)<.0001)&(a.ndet==1)&~t.night.isin((x.mjd-.6).astype(int))].reset_index(drop=True)
    rows=[]
    for i,r in q.iterrows():
        if (ROOT/'halt').exists():raise SystemExit
        b=y[y.objectid.isin([r.seed,r.other])]
        d=pd.concat([x,b],ignore_index=True)
        assert not set(t.night)&set((d.mjd-.6).astype(int))
        f=Fit(d.mjd,'W84',d.ra,d.dec,d.sig,epoch=s.epoch.iloc[0],limits=(55000.,62000.)).solve(r[statecols].to_numpy(float))
        assert abs(f.rms-r.rms)<.001
        pos,c,_=f.predict(t.mid.to_numpy(),'W84')
        u=vec(*pos.T)
        z=AS*np.einsum('nij,nj->ni',basis(u)[:,:2],vec(t.ora,t.odec)-u)
        chi=np.einsum('ni,nij,nj->n',z,np.linalg.inv(c+.22**2*np.eye(2)),z)
        v=t[['id','night','expnum','limitV']].copy()
        v['gap']=norm(z)
        v['distance']=np.sqrt(chi)
        v['margin']=t['pad']-AS*norm(u-vec(t.pra,t.pdec))
        v['i']=i
        v['H']=r.H
        v['good']=r.width and r.dV<.7 and r.e<1 and r.err<.7
        v['ra'],v['dec']=pos.T
        rows.append(v)
    result=pd.concat(rows,ignore_index=True)
    print('nights\n',result.groupby('night').agg({'expnum':'nunique','id':'nunique','gap':'min','distance':'min','margin':'min'}).round(4).to_string())
    print('all',len(q),'H and distance ranges',q.H.min(),q.H.max(),q.r.min(),q.r.max())
    for sel in [result,result[result.good]]:
        print('trials',sel.i.nunique(),'closest')
        print(sel.nsmallest(5,'distance').round(4).to_string(index=False))
    return result
if __name__=='__main__':
    w=ROOT/'angular'/'single'/'stitch'/key
    forecasts(w,all_visits()).to_csv(w/'long'/'three'/'unused.csv.gz',index=False)
