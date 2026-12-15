"""Reproduce the two well-sampled XMM-LSS motions and test later detections."""
from xmm_paths import *
from proximity import state
from sky import AS,norm,vec
saved=Path('measurements')
def save():
    cat=update()
    positions=[]
    starts=[]
    nearest=[]
    for k in (0,1):
        d,r=read(k)
        b=pd.read_csv(xmm/f'epoch/{k}-61340.csv')
        assert set(d.measurement_id)<=set(b.measurement_id)
        b['first']=b.measurement_id.isin(d.measurement_id)
        positions.append(b.assign(key=k))
        starts.append(r)
        for t in [d.iloc[0],d.iloc[len(d)//2],d.iloc[-1]]:
            item=cat.near(t.utc,'X05',t.ra,t.dec,2)
            for nm,gap in item:
                j=np.flatnonzero(cat.name==nm).item()
                nearest.append(dict(key=k,utc=t.utc,ra=t.ra,dec=t.dec,approx=gap,name=nm,epoch=cat.t[j],**dict(zip(cols,state(cat,j)))))
    pd.DataFrame(starts).to_csv(saved/'xmm-start.csv',index=False)
    pd.concat(positions,ignore_index=True).to_csv(saved/'xmm-positions.csv',index=False)
    pd.DataFrame(nearest).to_csv(saved/'xmm-nearest.csv',index=False)

def diameter(g,d):
    dist=elements(g.state)['r']
    _,_,rho=g.predict(d.utc.values,'X05')
    H=np.median(d.V-5*np.log10(dist*rho))
    value=1329.*10**(-H/5.)
    print('H proxy',H,'albedo for 400 km',(value/400.)**2,'diameter grid',value/np.sqrt([.04,.08,.12,.16]),flush=True)

def verify(freeze=False):
    a=pd.read_csv(saved/'xmm-positions.csv')
    st=pd.read_csv(saved/'xmm-start.csv')
    nn=pd.read_csv(saved/'xmm-nearest.csv')
    checks=[]
    for k,d in a.groupby('key'):
        d=d.sort_values('utc').reset_index(drop=True)
        assert d.visit.is_unique and d.measurement_id.is_unique and d.ssobjectid.fillna(0).eq(0).all()
        assert not (d.isnegative|d.isdipole).any()
        b=d[d['first']]
        extra=d[~d['first']]
        r=st[st.case==k].iloc[0]
        g=summarize(b,r,k)
        from xmm_prior import repeat
        assert repeat(pd.read_csv(saved/f'xmm-prior-{k}.csv'),g,b)==0
        if len(extra):
            y=at(g,extra)
            sep=AS*norm(vec(y.ra,y.dec)-vec(*list(fields())[0][:2]))/3600.
            print('held',y[['measurement_id','visit','utc','dist','sigma']].round(5).to_string(index=False))
            print('field separations',sep,'gap',min(y.utc)-max(b.utc),flush=True)
            assert np.all(sep>1.4) and max(y.dist)<.2 and min(y.utc)>max(b.utc)+10.
        f=force(d,r)
        el=elements(f.state)
        print('joint',k,len(d),'nights',d.utc.astype(int).nunique(),'RMS',f.rms,'max',norm(f.res).max(),'r',el['r'],flush=True)
        diameter(f,d)
        # Catalog short arcs can be far from their true positions.
        # Propagate the nearest objects from the frozen coarse screen.
        errors=[]
        for name,u in nn[nn.key==k].groupby('name'):
            z=u.iloc[0]
            h=Fit(d.utc,'X05',d.ra,d.dec,.2,epoch=z.epoch)
            p=h.evaluate(z[cols].values.astype(float),h.t,h.obs)[0]
            errors.append((name,AS*norm(p-h.v).min()))
        print('closest among frozen comparisons',min(errors,key=lambda u:u[1]),flush=True)
        # Split chronologically to test extrapolation in both directions.
        days=sorted(d.utc.astype(int).unique())
        for left in (True,False):
            mask=d.utc.astype(int).isin(days[:len(days)//2])==left
            v=force(d[mask],r)
            z=at(v,d[~mask])
            print('train early',left,'held',len(z),'rms',np.mean(z.dist**2)**.5,'max',max(z.dist),'formal',max(z.sigma),flush=True)
        if freeze:
            pd.DataFrame(f.cov,columns=cols).to_csv(saved/f'xmm-cov-{k}.csv',index=False)
        checks.append(dict(key=k,epoch=f.epoch,n=len(d),rms=f.rms,**el,**dict(zip(cols,f.state))))
    path=saved/'xmm-joint.csv'
    if freeze:pd.DataFrame(checks).to_csv(path,index=False)
    else:np.testing.assert_allclose(pd.DataFrame(checks)[cols],pd.read_csv(path)[cols],atol=.00001)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    a=p.parse_args()
    if a.freeze:save()
    verify(a.freeze)
