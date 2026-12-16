"""Freeze the alternative clean September maximum, then use a full August+September arc."""
from decam_endpointcenter import *

def snapshot(w,group,index=45,offset=(1.5,1.25)):
    p=w/'forecast'
    s=pd.read_csv(w/'astrometry'/'family.csv').iloc[[index]]
    t=group.mid.to_numpy()
    v=predict(s[statecols].to_numpy(),tdb(t)-s.epoch.iloc[0],observer(t,'W84'))[0][0]
    z=np.mgrid[-20:21,-20:21].reshape(2,-1).T*.04+np.array(offset)
    data=np.stack([response(p,r,v[[i]],z)[0] for i,r in enumerate(group.itertuples())])
    q=np.clip(data,-5,7).mean(axis=0)
    a=np.nanargmax(q)
    center=t.mean()
    m=predict(s[statecols].to_numpy(),tdb(np.array([center]))-s.epoch.iloc[0],observer(np.array([center]),'W84'))[0][0,0]
    u=unit(m+z[a]@basis(m)[:2]/AS)
    ra,dec=lonlat(u)
    print(group.expnum.tolist(),np.round(z[a],3),np.round(data[:,a],2),round(ra,7),round(dec,7),flush=True)
    return dict(mjd=center,ra=ra,dec=dec,sig=max(.13,.65/max(1.,q[a]*np.sqrt(len(group)))),peak=q[a],n=len(group),
                exposures=' '.join(map(str,group.expnum)),V=24.12)

def check(w,use2=False,index=45,offset=(1.5,1.25)):
    p=w/'forecast'
    out=w/'astrometry'/('twonights' if use2 else 'onenight')
    out.mkdir(exist_ok=True)
    q=pd.read_csv(p/'plan.csv')
    d=q[q.expnum.isin([898789,898790,898791,898793])]
    visits=[snapshot(w,d,index,offset)]
    if use2:
        v=q[q.expnum==899120]
        visits.append(snapshot(w,v,index,offset))
    z=pd.concat([pd.read_csv(w/'astrometry'/'motion.csv'),pd.DataFrame(visits)],ignore_index=True)
    s=constrained(z,35.,82.,920,39)
    b=s[s.delta<9]
    print('range',len(b),np.round([b.r.min(),b.r.max(),b.H.min(),b.H.max()],4),flush=True)
    a=b.iloc[0]
    print('best',a[['r','rms','chi','max','H']].round(4).to_dict(),flush=True)
    f=Fit(z.mjd,'W84',z.ra,z.dec,z.sig,epoch=a.epoch,limits=(54900.,62000.)).solve(a[statecols].to_numpy(float))
    print('unrestricted',round(f.rms,4),{k:round(float(v),4) for k,v in elements(f.state).items()})
    t=q.mid.to_numpy()
    u=predict(b[statecols].to_numpy(),tdb(t)-b.epoch.iloc[0],observer(t,'W84'))[0]
    off=controls()
    r0=pd.read_csv(p/'dr10.csv')
    rows=[]
    for j,r in enumerate(q.itertuples()):
        if r.night<58752:continue
        dr=min(AS*norm(vec(r0.ra,r0.dec)-u[0,j]))
        ra,dec=lonlat(u[0,j])
        spread=max(AS*norm(u[:,j]-u[0,j]))
        row=dict(expnum=r.expnum,night=r.night,mid=r.mid,ra=ra,dec=dec,spread=spread,dr10=dr)
        if (p/f'{r.expnum}.fits').exists():
            v=response(p,r,u[[0],j],off)[0]
            row.update(score=v[0],exceed=np.sum(v[1:]>=v[0]),total=np.isfinite(v[1:]).sum())
        rows.append(row)
    h=pd.DataFrame(rows)
    print(h.round(5).to_string(index=False),flush=True)
    h.to_csv(out/'plan.csv',index=False)
    z.to_csv(out/'motion.csv',index=False)
    b.to_csv(out/'family.csv',index=False)
    return b,z

if __name__=='__main__':
    w=area/'4'/'106231_13010'/'broad'
    check(w)
    check(w,True)
