"""Search predicted regions in other scans including primary detections."""
from stripe_recover import *
from stripe_api import query,requests


def views(d):
    r=d.iloc[0]
    t0=int(d.mjd.mean())
    f=query(f'''select top 4000 f.fieldID,f.run,f.rerun,f.camcol,f.field,f.ra,f.dec,f.mjd_r,f.quality
        from Field f where f.ra between {r.ra-2.5:.6f} and {r.ra+2.5:.6f} and f.dec between {r.dec-1.5:.6f} and {r.dec+1.5:.6f}
        and f.mjd_r between {t0-105} and {t0+105} and f.run not in (106,206)''')
    return f


def run(i,k,n):
    w=out/f'{i:03d}'
    pair=pd.read_csv(w/'pairs.csv').iloc[k]
    d=pd.read_csv(w/'sources.csv')
    d=d[d.id.isin([pair['first'],pair['last']])].copy()
    a,s=grid(d)
    if not len(s):return
    f=views(d)
    print('frames',len(f),'runs',f.run.nunique(),flush=True)
    options=[]
    for run,p in f.groupby('run'):
        if run in d.run.values:continue
        # Iterate along the scan direction. Broad tolerance for edge coverage.
        t=p.mjd_r.median()
        for repeat in range(2):
            b=np.array([t])
            v=predict(s,tdb(b)-a.epoch,observer(b,site))[0][:,0]
            from sky import lonlat
            c=unit(v.mean(0))
            ra,dec=lonlat(c)
            q=AS*norm(vec(p.ra,p.dec)-c)/3600
            idx=q.argmin()
            t=p.mjd_r.iloc[idx]
        radius=max(10.,AS*norm(v-c).max()+5.)
        options.append(dict(run=run,mjd=t,ra=ra,dec=dec,radius=radius,nearest=q.min(),
                          score=p.quality.iloc[idx],days=abs(t-a.epoch)))
    if not options:return
    z=pd.DataFrame(options).sort_values('days')
    z.to_csv(w/f'fields-{k}.csv',index=False)
    print(z.round(4).head(25).to_string(index=False),flush=True)
    count=0
    for r in z[(z.nearest<.24)&(z.radius<460)].itertuples():
        if count>=n or (ROOT/'halt').exists() or (folder/'stop').exists():break
        count+=1
        sql=f'''select top 5000 p.objID,p.run,p.ra,p.dec,p.psfMag_g as g,p.psfMag_r as r,p.psfMag_i as i,
            p.psfMagErr_r as err,p.rowv,p.colv,p.rowc,f.mjd_r,f.quality,p.type,p.resolveStatus
            from dbo.fGetNearbyObjAllEq({r.ra:.7f},{r.dec:.7f},{r.radius/60:.6f}) n
            join PhotoObjAll p on n.objID=p.objID join Field f on p.fieldID=f.fieldID
            where p.run={r.run} and p.psfMag_r between 14 and 24'''
        try:q=query(sql)
        except (ValueError,requests.RequestException) as e:
            print('problem',r.run,str(e)[:85],flush=True)
            if getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):break
            time.sleep(20)
            continue
        from astropy.time import Time
        q['mjd']=Time(q.mjd_r.values+q.rowc.values*3.0471e-7,format='mjd',scale='tai').utc.mjd if len(q) else 0.
        q['sep']=np.inf
        q['depth']=np.nan
        for j,src in q.iterrows():
            t=np.array([src.mjd])
            pred=predict(s,tdb(t)-a.epoch,observer(t,site))[0][:,0]
            sep=AS*norm(pred-vec(src.ra,src.dec))
            b=sep.argmin()
            q.loc[j,'sep']=sep[b]
            q.loc[j,'depth']=norm(s[b,:3])
        q=q.sort_values('sep')
        print('run',r.run,'rows',len(q),'within 1 arcsec',sum(q.sep<1),flush=True)
        print(q[['objID','mjd','ra','dec','r','err','sep','depth']].round(5).head(3).to_string(index=False),flush=True)
        q.to_csv(w/f'run-{k}-{r.run}.csv',index=False)
        time.sleep(15)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tile',type=int)
    p.add_argument('pair',type=int)
    p.add_argument('--limit',type=int,default=5)
    a=p.parse_args()
    run(a.tile,a.pair,a.limit)
