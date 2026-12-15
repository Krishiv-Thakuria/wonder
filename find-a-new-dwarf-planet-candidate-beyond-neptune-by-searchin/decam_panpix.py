"""Get F51 science and comparison warps for the June 2013 DECam group."""
from decam_warps import *
from astropy.io import fits
import io,re,os,subprocess
from types import SimpleNamespace
def schedule():
    u=pd.read_csv(where/'visits.csv')
    x=pd.read_csv(where/'range.txt.gz',sep=r'\s+')
    st,e,_=cloud(pd.read_csv(saved/'points.csv'),.13,19)
    rows=[]
    for day in [56486,56488,56474,56479,56501]:
        a=u[u.mjd.astype(int)==day]
        for band,q in a.groupby('filter'):
            z=tracks(st,e,q.mjd.to_numpy())
            ra,dec=lonlat(z.reshape(-1,3))
            x0,y0=(ra.max()+ra.min())/2,(dec.max()+dec.min())/2
            size=round(260+4.*max(np.ptp(ra)*3300,np.ptp(dec)*3600))
            for (proj,sub),b in q.groupby(['projcell','subcell']):
                archive=x[(x.projcell==proj)&(x.subcell==sub)&(x['filter']==band)&(x.badflag==0)&(abs(x.mjd-day)>115)]
                archive=archive.drop_duplicates('filename').sort_values('mjd')
                print(day,band,sub,'images reference',len(b),len(archive),size,flush=True)
                if len(archive)>8:
                    archive=archive.iloc[np.linspace(0,len(archive)-1,8).astype(int)]
                for kind,g in [('science',b),('reference',archive)]:
                    for r in g.itertuples():
                        rows.append(dict(day=day,kind=kind,band=band,proj=proj,sub=sub,mjd=r.mjd,ra=x0,dec=y0,size=size,
                                filename=r.filename,key=str(day)+'-'+r.shortname))
    return pd.DataFrame(rows)
def cutouts(first,last,name='pan-plan.csv'):
    folder=where/'cuts'
    folder.mkdir(exist_ok=True,parents=True)
    p=where/name
    if not p.exists():schedule().to_csv(p,index=False)
    a=pd.read_csv(p)
    a=a[a.day.between(first,last)].copy()
    print('plan',len(a),flush=True)
    a['order']=a.groupby(['day','band','sub','kind']).cumcount()
    a=a.sort_values(['order','day','kind'])
    failed=0
    for r in a.itertuples():
        if (ROOT/'halt').exists() or (where/'stop').exists():return
        if int(subprocess.check_output(['du','-sk',os.environ.get('BASE','.')]).split()[0])*1024>18.95e9:return
        if sum(h.stat().st_size for h in folder.glob('*.gz'))>80e6:return
        assert re.fullmatch(r'[0-9]+-rings[.a-z0-9_]+\.fits',r.key)
        assert r.filename.startswith('/rings.') and '..' not in r.filename
        f=folder/(r.key+'.gz')
        if f.exists():continue
        try:
            res=requests.get(base+'fitscut.cgi',params={'ra':round(r.ra,7),'dec':round(r.dec,7),'red':r.filename,'size':r.size,'format':'fits'},timeout=(23,100))
            res.raise_for_status()
            if not res.content.startswith(b'SIMPLE') or len(res.content)>8e6:raise ValueError(res.content[:110])
            im=fits.getdata(io.BytesIO(res.content))
            print(r.day,r.kind,r.band,r.mjd,im.shape,round(np.isfinite(im).mean(),3),flush=True)
            f.write_bytes(gzip.compress(res.content,compresslevel=3,mtime=0))
            failed=0
        except (requests.RequestException,ValueError,OSError) as exc:
            print('error',type(exc).__name__,str(exc)[:110],flush=True)
            failed+=1
            if failed>=4 or getattr(getattr(exc,'response',None),'status_code',0) in (401,403,429):return
        time.sleep(8+failed*24)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--first',type=int,default=56474)
    p.add_argument('--last',type=int,default=56488)
    a=p.parse_args()
    cutouts(a.first,a.last)
