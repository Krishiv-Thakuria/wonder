"""Reintegrate proposed extra apparitions with individual exposures and check surrounding objects."""
from canfind_link import *
from canfind_chain import residual
from decam_colorblind import retrieve
links=[['124970_1327','122405_16906'],['124970_1240','122917_19288']]
extra=[['125483_20813','121378_12676'],['124970_6561','120865_9966'],['124970_6420','120865_9960'],['124970_13115','120865_9959']]
def check(w,ex,live=False,more=False):
    p=w/('repeats2' if more else 'repeats')
    b=pd.read_csv(w/'links.csv').set_index('id')
    m=pd.read_csv(w/'motion.csv')
    t=pd.read_csv(w/'family.csv').epoch.iloc[0]
    y=timed(pd.read_csv(p/'measure.csv.gz'),ex)
    y['width']=y.fwhm.to_numpy()/ex.set_index('exposure').loc[y.exposure,'fwhm'].to_numpy()
    print(y[['objectid','measid','mjd','ra','dec','V','filter','width','flags']].round(5).to_string(index=False))
    for a,h in (extra if more else links):
        def fit(x,s):
            return Fit(x.mjd,'W84',x.ra,x.dec,x.sig,epoch=t,limits=(55000.,62000.)).solve(s)
        x=pd.concat([m,y[y.objectid.isin([a,h])]],ignore_index=True)
        f=fit(x,b.loc[a,statecols].to_numpy(float))
        print(a,h,'fit',len(x),'RMS',f.rms,'max',max(norm(f.res)),'elements',elements(f.state))
        for i in [a,h]:
            hold=x.objectid==i
            g=fit(x[~hold],f.state)
            err,sig=residual(g,x[hold].assign(code='W84'))
            print('omit',i,'error',err,'major',sig)
        loc=ex[(AS*norm(vec(ex.ra,ex.dec)-vec(x.ra.mean(),x.dec.mean()))<14*3600)].copy()
        loc=loc[~loc.expnum.isin(x.expnum)].copy()
        loc['mid']=loc.mjd+loc.exptime/172800.
        loc['night']=(loc.mid-.6).astype(int)
        rd,cov,_=f.predict(loc.mid.to_numpy(),'W84')
        loc['pra'],loc['pdec']=rd.T
        loc['sep']=AS*norm(vec(*rd.T)-vec(loc.ra,loc.dec))/3600.
        loc['sig']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
        loc['lim']=loc.depth95+loc['filter'].str.lower().map(color)
        loc=loc[(loc.sep<.97)&(loc.lim>22.28)&(loc.sig<1.7)]
        print('additional',len(loc),'nights',loc.night.nunique(),flush=True)
        print(loc.groupby('night').agg({'sig':'min','lim':'max','expnum':'size'}).round(3).head(12).to_string(),flush=True)
        if live:loc.to_csv(p/f'plan-{a}.csv',index=False)
    if live:
        z=retrieve(y,p/'surround.csv.gz',.0065)
        for r in y.itertuples():
            ds=AS*norm(vec(z.ra,z.dec)-vec(r.ra,r.dec))
            print(r.objectid,z[ds<5].assign(sep=ds[ds<5])[['id','mjd','deltamjd','ndet','sep']].round(4).head(10).to_string(index=False))
if __name__=='__main__':check(folder/'window-99232',all_visits(),True)

def additional(p,live=False,more=False):
    from canfind_windows import sql
    from types import SimpleNamespace
    for a,h in (extra if more else links):
        y=pd.read_csv(p/f'plan-{a}.csv')
        y['pad']=6.+4*y.sig
        dest=p/f'other-{a}.csv.gz'
        fresh=not dest.exists()
        if fresh:
            if not live or (ROOT/'halt').exists() or (folder/'stop').exists():return
            raw=nsc(sql(SimpleNamespace(V=23.1),y),timeout=200)
            if not raw.startswith(b'id,ra,dec') or raw.count(b'\n')>=30000:raise ValueError(raw[:112])
            write(dest,raw)
        d=pd.read_csv(dest)
        ii,jj=np.where(abs(d.mjd.to_numpy()[:,None]-y.mjd.to_numpy())<.00005+.65*d.deltamjd.to_numpy()[:,None])
        z=d.iloc[ii].copy()
        z['distance']=AS*norm(vec(z.ra,z.dec)-vec(y.pra,y.pdec)[jj])
        z['expnum']=y.expnum.to_numpy()[jj]
        print(a,len(y),'visits',len(d),'sources',len(z),'compatible times',flush=True)
        print(z.nsmallest(6,'distance')[['id','mjd','ndet','distance','expnum']].round(4).to_string(index=False),flush=True)
        if fresh:time.sleep(94)

def streaks(p,ex):
    from canfind_validate import rate
    from sky import SYSTEM
    d=timed(pd.read_csv(p/'detail'/'measure.csv.gz'),ex)
    for prefix in ['125483_','124970_131']:
        y=d[d.objectid.str.startswith(prefix)&(d.mjd<58525.30)].copy()
        assert y.expnum.is_unique
        t=rate(y,ex.set_index('exposure'))
        # Bound any barycentric body outside 30 au over the short series.
        t0=t['mjd']
        o=observer(np.linspace(y.mjd.min(),y.mjd.max(),30),'W84')
        speed=max(norm(np.diff(o,axis=0)))*29/np.ptp(y.mjd.to_numpy())
        limit=AS*(speed+np.sqrt(2*SYSTEM/30.))/(30-max(norm(o)))/24.
        print('streak',prefix,len(y),'hours',t['span'],'rms',t['rms'],'speed',np.hypot(t['vx'],t['vy']),'err',t['err'],'outer limit',limit,flush=True)
