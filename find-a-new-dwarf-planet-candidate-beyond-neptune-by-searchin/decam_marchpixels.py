"""Test DECam pixels where 2016, 2026 and a single 2019 visit predict the other dates."""
from decam_marchthird import *
from plane_chips import find_archive
from decam_endpointpixels import read
from decam_endpointstack import response,controls
from types import SimpleNamespace
import requests,time
def tracks(p=w):
    d=plan(p)
    d=d[(d.mjd>58000)&(d.sep<1.04)].sort_values('mjd')
    x=pd.read_csv(p/'updated.csv').assign(code='W84')
    y=pd.read_csv(p/'DO69.csv',dtype={'code':str}).assign(sig=.16)
    t=timed(pd.read_csv(p/'third.csv.gz'),d).assign(code='W84')
    a=pd.read_csv(p/'solutions.csv').iloc[1]
    rows=[]
    for expnum in [822865,827419,820939]:
        z=pd.concat([x,y,t[t.expnum==expnum]],ignore_index=True)
        f=Fit(z.mjd,z.code.to_numpy(),z.ra,z.dec,z.sig,epoch=a.epoch,limits=(55000.,62000.)).solve(a[statecols].to_numpy(float))
        b=d[abs(d.mid-t[t.expnum==expnum].mjd.iat[0])>.5].copy()
        u,c,_=f.predict(b.mid,'W84')
        b['ra0'],b['dec0']=u.T
        b['prior']=expnum
        b['sigma']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
        rows.append(b)
    return pd.concat(rows).drop_duplicates('expnum').sort_values('mjd')
def collect():
    p=w/'pixels'
    p.mkdir(exist_ok=True)
    d=tracks()
    d.to_csv(p/'forecast.csv',index=False)
    fail=0
    for r in d.itertuples():
        if (ROOT/'halt').exists() or (p/'stop').exists():break
        if r.expnum not in [820939,822865,827419] or (p/f'{r.expnum}.fits').exists():continue
        try:
            q=find_archive(p,r)
            if q is not None:
                b=SimpleNamespace(expnum=r.expnum,mid=r.mid,fwhm=r.fwhm,pra=r.ra0,pdec=r.dec0,md5sum=q.md5sum)
                if read(b,p,limit=6 if r.expnum!=827419 else 62):print('measured',sample(p,r),flush=True)
            fail=0
        except (AssertionError,ValueError,requests.RequestException) as e:
            print(str(e)[:96],flush=True)
            fail+=1
            if fail>=2 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
        time.sleep(90)
def sample(p,r):
    z=response(p,r,vec([r.ra0],[r.dec0]),controls())[0]
    return r.expnum,r.prior,round(r.sigma,4),round(z[0],3),int(sum(z[1:]>=z[0])),int(sum(np.isfinite(z[1:])))
if __name__=='__main__':collect()
