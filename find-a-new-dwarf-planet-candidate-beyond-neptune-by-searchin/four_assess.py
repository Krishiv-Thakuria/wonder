"""Sensitivity of the nine five-night solutions to the astrometry error scale."""
from four_external import *
from four_rank import collect
from pathlib import Path
saved=Path('measurements')

def freeze():
    scans=[]
    orbits=[]
    observations=[]
    audits=[]
    for sub in ['fields-2150-83','outer-2400-83']:
        a,b=collect(base/sub)
        scans.append(a.assign(group=sub))
        for _,r in b.iterrows():
            w=base/sub/r.tile
            d=pd.read_csv(w/'positions.csv')
            d=d[d.id.isin(r.ids.split())].sort_values('mjd')
            key=f'{r.tile}-{r.case}'
            observations.append(d.assign(ref=key))
            orbits.append(dict(r,ref=key))
            audits.append(json.loads((outer/(key+'-audit.json')).read_text()))
    pd.concat(scans,ignore_index=True).to_csv(saved/'y4-wide.csv',index=False)
    pd.concat(observations,ignore_index=True).to_csv(saved/'y4-inputs.csv',index=False)
    pd.DataFrame(orbits).to_csv(saved/'y4-paths.csv',index=False)
    pd.DataFrame(audits).to_csv(saved/'y4-audit.csv',index=False)

def differences():
    out=[]
    d=pd.read_csv(saved/'y4-inputs.csv')
    s=pd.read_csv(saved/'y4-paths.csv')
    old=pd.read_csv(saved/'y4-audit.csv').set_index('ref')
    for _,r in s.iterrows():
        a=d[d.ref==r.ref].sort_values('mjd')
        assert set(a.id)==set(r.ids.split()) and len(a)==5
        g=fit(a,r)
        assert abs(g.rms-r.rms)<.0003
        sig=np.maximum(a.raerr,a.decerr).to_numpy()
        t=a.mjd.values
        bands=a.groupby('filter').mag
        rec=dict(ref=r.ref,r=r.r,n=a.year.nunique(),dv=np.ptp(a.V),same=(bands.max()-bands.min()).max())
        for floor in (.06,.09,.15,.20,.25):
            var=sig**2+floor**2
            h=Fit(t,site,a.ra,a.dec,np.sqrt(var),epoch=g.epoch).solve(g.state)
            chi=np.sum(norm(h.res)**2/var)
            if floor==.09:np.testing.assert_allclose(chi,old.loc[r.ref].chi,atol=.01)
            rec[f'p{round(floor*100):02d}']=chi2.sf(chi,2*len(t)-6)
        miss=[]
        for day in sorted(a.mjd.astype(int).unique()):
            keep=a.mjd.astype(int)!=day
            f=fit(a[keep],r)
            p,c,_=f.predict(t[~keep],site)
            sep=AS*norm(vec(*p.T)-vec(a.ra[~keep],a.dec[~keep]))
            miss.append(sep[0])
        rec.update(worst=max(miss),median=np.median(miss))
        print(r.ref,round(max(miss),3),round(rec['p09'],6),round(rec['p20'],4),flush=True)
        out.append(rec)
    return pd.DataFrame(out)
def run(freeze_data):
    if freeze_data:freeze()
    a=pd.read_csv(saved/'y4-wide.csv')
    print(a.groupby('group').size().to_dict())
    print(a.drop(columns=['tile','group']).sum().to_dict())
    d=differences()
    print(d.round(4).to_string(index=False))
    print('p >= 0.05',d.filter(regex='^p').ge(.05).sum().to_dict())
    p=saved/'y4-sensitivity.csv'
    if freeze_data:d.to_csv(p,index=False)
    else:np.testing.assert_allclose(pd.read_csv(p).drop(columns='ref'),d.drop(columns='ref'),atol=.005)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    run(p.parse_args().freeze)
