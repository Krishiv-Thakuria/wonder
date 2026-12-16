"""Four-season hypothesis for G5sd1ur. Compute predictions before testing more pixels."""
from decam_juneforecast import packet,folder,statecols,vec,Fit,AS,norm,pd,np,sys,elements,Path
from orbit import Gravity
from astropy.time import Time
dest=Path('measurements/g5-four')
ids=['131156_24478','131158_27930','131672_32556']
def freeze():
    dest.mkdir(exist_ok=True)
    d=pd.read_csv(folder.parent/'combined'/'objects.csv.gz')
    z=d[d.id.isin(ids)].sort_values('mid')
    assert (z.id.to_numpy()==ids).all() and z.ndet.max()==1
    z.to_csv(dest/'late.csv',index=False)
    f=pd.read_csv(folder/'mixed'/'three.csv')
    h=f[(f.seed==ids[2])&(f.other==ids[1])]
    assert len(h)==1
    h[['epoch']+statecols].to_csv(dest/'initial.csv',index=False)
    v=pd.read_csv(folder/'all_visits.csv')
    v[['expnum','exposure','filter','mjd','exptime','mid','ra','dec','fwhm','depth95']].to_csv(dest/'visits.csv',index=False)
    a=pd.read_csv(folder/'delve'/'visits.csv').rename(columns={'ra_center':'ra','dec_center':'dec'})
    a['mid']=Time(a.dateobs_center.to_list(),format='isot',scale='utc').mjd
    a[['ra','dec','dateobs_center','exposure','band','mid']].to_csv(dest/'delve.csv',index=False)
def data():
    a=pd.read_csv(packet/'may.csv')
    b=pd.read_csv(packet/'centroids.csv')
    c=pd.read_csv(packet/'g5.csv').iloc[[-1]].assign(sig=.25,objectid='G5sd1ur')
    z=pd.read_csv(dest/'late.csv')
    d=pd.read_csv(dest/'visits.csv').set_index('expnum')
    assert max(abs(z.mid-z.mjd-d.loc[z.expnum].exptime.to_numpy()/172800.))<2.e-8
    z['sig']=np.clip(np.hypot(np.maximum(z.raerr,z.decerr),.085),.102,.27)
    z['mjd']=z.mid
    z['objectid']=z.id
    x=pd.concat([u[['mjd','ra','dec','sig','objectid']] for u in [a,b,c,z]],ignore_index=True)
    assert len(x)==17 and x.mjd.is_unique and x.mjd.is_monotonic_increasing
    return x,pd.read_csv(dest/'initial.csv').iloc[0]
def solve(x,r):
    return Fit(x.mjd,'W84',x.ra,x.dec,x.sig,epoch=r.epoch,limits=(49000.,62700.)).solve(r[statecols].to_numpy(float))
def plan(f,d,site='W84'):
    d=d.copy()
    uv,cov,rg=f.predict(d.mid.to_numpy(),site)
    d['pra'],d['pdec']=uv.T
    d['c00'],d['c01'],d['c11']=cov[:,0,0],cov[:,0,1],cov[:,1,1]
    d['minor'],d['major']=np.sqrt(np.linalg.eigvalsh(cov)).T
    d['range_au']=rg
    if 'ra' in d:
        d['separation_deg']=AS*norm(vec(*uv.T)-vec(d.ra,d.dec))/3600.
        d=d[d.separation_deg<1.13].copy()
    return d
def run(freeze_outputs=False):
    x,r=data()
    f=solve(x,r)
    el=elements(f.state)
    print('fit',len(x),f.rms,f.chi2,dict((k,round(float(v),7)) for k,v in el.items()))
    assert f.rms<.15 and el['q']>42.
    x['east'],x['north']=f.res.T
    checks=[]
    for k in ids:
        y=x[x.objectid==k]
        g=solve(x[x.objectid!=k],r)
        u,c,_=g.predict(y.mjd.to_numpy(),'W84')
        miss=norm(vec(*u.T)-vec(y.ra,y.dec))[0]*AS
        assert miss<.13
        checks.append(dict(id=k,miss=miss,major=np.sqrt(np.linalg.eigvalsh(c)[0,1])))
    print('omissions',pd.DataFrame(checks).round(5).to_string(index=False))
    v=plan(f,pd.read_csv(dest/'visits.csv'))
    v['used']=np.min(abs(v.mid.to_numpy()[:,None]-x.mjd.to_numpy()),axis=1)<.00005
    q=v[~v.used]
    print(q[['expnum','mid','filter','pra','pdec','major']].round(7).to_string(index=False))
    a=plan(f,pd.read_csv(dest/'delve.csv'))
    print('DELVE windows',len(a))
    u=pd.DataFrame([dict(epoch=f.epoch,**el,**dict(zip(statecols,f.state)))])
    if freeze_outputs:
        for name,z in [('state',u),('residuals',x),('checks',pd.DataFrame(checks)),('predictions',v),('later',a)]:
            z.to_csv(dest/(name+'.csv'),index=False)
    else:
        saved=pd.read_csv(dest/'predictions.csv')
        assert (v.expnum.to_numpy()==saved.expnum.to_numpy()).all()
        assert np.max(AS*norm(vec(saved.pra,saved.pdec)-vec(v.pra,v.pdec)))<.001
    return x,f
if __name__=='__main__':
    if '--freeze' in sys.argv:freeze()
    run('--freeze' in sys.argv)
