"""Independent PS1 warp checks for four-year mixed-survey trials."""
from sky_fourfit import *
from ps1 import base as host,retrieve
from astropy.io import fits
from astropy.wcs import WCS,FITSFixedWarning
from astropy.time import Time
from ps1_measure import filtered
from pixels import project,unproject,mad
from scipy.ndimage import map_coordinates
import requests,io,warnings
def find(f,times,path):
    if path.exists():return pd.read_csv(path)
    sky=f.predict(times,'F51')[0]
    source=''.join('%.7f %.7f\n'%(a,b) for a,b in sky)
    r=requests.post(host+'ps1filenames.py',data={'type':'warp','filters':'ri'},
                files={'file':('positions.txt',source)},timeout=(25,175))
    r.raise_for_status()
    if not r.text.startswith('projcell'):raise ValueError(r.text[:62])
    a=pd.read_csv(io.BytesIO(r.content),sep=r'\s+')
    a.to_csv(path,index=False)
    return a

def footprints(f,d):
    path=d/'ps1.csv'
    if path.exists():return pd.read_csv(path)
    t=np.arange(56500.,57070.,5.)
    x=find(f,t,d/'windows.csv.gz')
    x=x[(x.badflag==0)&x.mjd.between(t[0],t[-1])].drop_duplicates('filename')
    if not len(x):return x
    pos,cov,_=f.predict(x.mjd.to_numpy(),'F51')
    x['pra'],x['pdec']=pos.T
    x['sig']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
    time.sleep(11)
    y=find(f,x.mjd.unique(),d/'exact.csv.gz')
    y=y.merge(x[['filename','pra','pdec','sig']],on='filename')
    y=y[(abs(y.ra-y.pra)<1.e-5)&(abs(y.dec-y.pdec)<1.e-5)].copy().drop_duplicates('mjd')
    y=y.rename(columns={'pra':'pred_ra','pdec':'pred_dec'}).sort_values('sig')
    y.to_csv(path,index=False)
    return y
def prediction(row,y):
    x=y[y.id.isin(row.ids.split())].sort_values('mjd')
    f=Fit(x.mjd,x.code.to_numpy(),x.ra,x.dec,x.sigma,epoch=row.epoch,limits=(54000.,63000.))
    f.solve(row[statecols].to_numpy(float))
    assert abs(f.rms-row.rms)<.0001
    return f,x
def gather(tile,row,n=12,d=folder/'tempaudit'):
    key=f'ps1-{tile}-{row}'
    dest=folder/key
    dest.mkdir(exist_ok=True)
    results=pd.read_csv(d/'individual.csv')
    r=results[(results.tile==tile)&(results.row==row)].iloc[0]
    f,x=prediction(r,measured(d))
    v=footprints(f,dest)
    print(key,'fields',len(v),flush=True)
    if not len(v):return
    v=v[np.min(abs(v.mjd.to_numpy()[:,None]-x.mjd.to_numpy()),axis=1)>1.]
    v=v[v.sig<2.].drop_duplicates('mjd').copy()
    order=v.drop_duplicates(subset=['mjd'])
    chosen=pd.concat([order.loc[~order.mjd.astype(int).duplicated()],order]).drop_duplicates('mjd').head(n)
    for a in chosen.itertuples():
        if stop() or (dest/'stop').exists():break
        if (dest/a.shortname).exists():continue
        path=retrieve(a,172,dest)
        print(key,round(a.mjd,5),a.filter,round(a.sig,3),path.stat().st_size,flush=True)
        time.sleep(31)
def audit(tile,row,d=folder/'tempaudit',files=None):
    src=folder/f'ps1-{tile}-{row}' if files is None else files
    results=pd.read_csv(d/'individual.csv')
    r=results[(results.tile==tile)&(results.row==row)].iloc[0]
    f,x=prediction(r,measured(d))
    rows=[]
    for a in pd.read_csv(src/'ps1.csv').itertuples():
        path=src/a.shortname
        if not path.exists():continue
        h=fits.getheader(path)
        t=Time(h['MJD-OBS'],format='mjd',scale=h['TIMESYS'].lower()).utc.mjd+h['EXPTIME']/172800
        assert abs(t-a.mjd)<.002
        rows.append((a,t,h))
    if not rows:return
    sky,cov,dist=f.predict(np.array([r[1] for r in rows]),'F51')
    out=[]
    for j,(a,t,h) in enumerate(rows):
        sigma=np.clip(h.get('CHIP.SEEING',5)/2.355,1.25,4.)
        d=dict(frame=a.shortname,t=t,band=a.filter,sig=a.sig,ra=sky[j,0],dec=sky[j,1])
        out.append(d)
        response=filtered(fits.getdata(src/a.shortname),sigma)
        if response is None:continue
        z,good,scatter=response
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',FITSFixedWarning)
            w=WCS(h,naxis=2)
        ij=w.all_world2pix(sky[j:j+1],0,quiet=True)[0]
        if not np.isfinite(ij).all():continue
        y,xp=np.indices(z.shape)
        rad=np.hypot(y-ij[1],xp-ij[0])*.25
        use=(rad<max(1.,3*a.sig+.28))&good
        if not use.any() or map_coordinates(good.astype(float),ij[::-1,None],order=1)[0]<.99:continue
        val=map_coordinates(z,ij[::-1,None],order=1)[0]
        zp=h['FPA.ZP']+2.5*np.log10(h['EXPTIME']/scatter)
        expected=x.V.median()-dict(r=.30,i=.54)[a.filter]
        d.update(flux=val,maximum=z[use].max(),mag5=zp-2.5*np.log10(5),expected=expected,
           sn=10**(.4*(zp-expected)))
    a=pd.DataFrame(out)
    print(tile,row,'total',len(a))
    if 'flux' in a:
        print(a.drop(columns=['frame','ra','dec']).round(3).to_string(index=False))
    return a

if __name__=='__main__':
    import sys
    if len(sys.argv)>1:
        gather(*map(int,sys.argv[1:]))
    else:
        for tile,row in [(50,6),(16,3)]:
            where=p/f'ps1-{tile}-{row}'
            a=audit(tile,row,p,where)
            old=pd.read_csv(where/'test.csv')
            assert np.allclose(a[['flux','maximum','mag5']],old[['flux','maximum','mag5']],equal_nan=True,atol=.001)
