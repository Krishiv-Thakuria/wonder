"""Check the complete DECam log against each sampled bright solution without a nominal-path cut."""
from decam_angularbridge import *
from north_fields import all_visits
def cover(s,ex,output=None):
    epoch=s.epoch.iloc[0]
    d=ex[abs(ex.mjd-epoch)>125].sort_values('mjd').reset_index(drop=True)
    t=d.mjd.to_numpy()+d.exptime.to_numpy()/172800.
    o=observer(t,'W84',True)
    dt=tdb(t)-epoch
    targets=vec(d.ra,d.dec)
    v=s[statecols].to_numpy()
    rows=[]
    allmin=np.full(len(s),np.inf)
    for k in range(0,len(d),1152):
        if (ROOT/'halt').exists():raise SystemExit
        sl=slice(k,k+1152)
        u=predict(v,dt[sl],o[sl])[0]
        sep=AS*norm(u-targets[sl])/3600.
        allmin=np.minimum(allmin,sep.min(axis=1))
        z=d.iloc[sl].copy()
        z['minimum']=sep.min(axis=0)
        z['fraction']=(sep<1.08).mean(axis=0)
        rows.append(z[z.minimum<1.20])
    z=pd.concat(rows)
    z['night']=(z.mjd-.6).astype(int)
    if output is not None:z.to_csv(output,index=False)
    print('tested',len(d),'visits against',len(s),'grid points','closest',round(allmin.min(),5),'states within 1.08 deg',sum(allmin<1.08),flush=True)
    print('within 1.2 deg',len(z),'nights',z.night.nunique(),flush=True)
    if len(z):print(z.groupby('night').agg({'fraction':'max','minimum':'min','depth95':'max','expnum':'count'}).sort_values('minimum').head(15).round(4).to_string())
    return z
def rebuild():
    from decam_angularverify44 import initial,frozen,profile
    from canfind_transfer import probe
    w=ROOT/'angular'/'single'/'stitch'/'117812_12300'/'bright'
    w.mkdir(exist_ok=True,parents=True)
    z,_=initial()
    z.to_csv(w/'motion.csv',index=False)
    r=profile(pd.read_csv(w/'motion.csv'),nr=1180,nv=39)
    r=r[r.delta<9]
    s=r.iloc[np.linspace(0,len(r)-1,720,dtype=int)]
    a=s[s.H<5.8]
    a.to_csv(w/'family.csv',index=False)
    print('original log')
    cover(a,pd.read_csv(frozen/'long'/'visits.csv'))
    print('complete eligible log')
    cover(a,all_visits(),w/'visits.csv')
    return w
windows=[(57451,57452),(57186,57189),(56802,56804),(57054,57055),(56769,56771),(56771,56773),(57184,57186),(57508,57509),(56799,56801),(57779,57780)]
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--retrieve',action='store_true')
    options=parser.parse_args()
    w=rebuild()
    if options.retrieve:
        from canfind_transfer import probe
        probe(0,windows,w)
