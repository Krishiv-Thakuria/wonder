"""Check the only untagged two-rate fit passing image widths and brightness agreement."""
from south_twoother import *
from decam_colorextra import query
from survey_api import nsc,write
from decam_pairpixels import expose
from types import SimpleNamespace
import requests
dest=base/'outside'/'case'
def initial():
    dest.mkdir(exist_ok=True)
    v=pd.read_csv(dest.parent/'selection.csv').iloc[1]
    assert v.tile==12 and v.trial==20
    d=pd.read_csv(base/'points.csv.gz')
    y=d[d.id.isin(v.ids.split())].sort_values('mjd')
    a=pd.read_csv(dest.parent/'plan.csv')
    return v,y,a[a.trial==1]
def omissions():
    v,y,a=initial()
    g=Gravity(55100.,61500.)
    for i in range(len(y)):
        z=y.iloc[[i]]
        x=y[y.expnum!=z.expnum.item()]
        f,c=solve(x,v,g)
        u,m,_=f.predict(z.mjd,z.code.to_numpy())
        print(i,z.expnum.item(),c['p'],c['q'],AS*norm(vec(*u.T)-vec(z.ra,z.dec)).item(),np.sqrt(np.linalg.eigvalsh(m)[0,1]),flush=True)
def lookup():
    v,y,a=initial()
    for z in y.itertuples():
        if stop():return
        f=dest/f'cone-{z.expnum}.txt'
        if not f.exists():
            q={'-ep':round(z.mjd+2400000.5,8),'-ra':z.ra,'-dec':z.dec,'-rs':90,'-mime':'text','-output':'basic','-observer':z.code,'-filter':0}
            r=requests.get('https://ssp.imcce.fr/webservices/skybot/api/conesearch.php',params=q,timeout=90)
            r.raise_for_status()
            if not r.text.lstrip().startswith('# Flag'):
                print('no usable response for',z.expnum,flush=True)
                return
            f.write_bytes(r.content)
            time.sleep(24)
        print(z.expnum,f.read_text().splitlines()[0],flush=True)
        for b in f.read_text().splitlines():
            if not b.startswith('#'):print(b[:136],flush=True)
def deeper():
    v,y,a=initial()
    ex=all_visits()
    d=a.merge(ex[['mjd','expnum','exposure']],on='expnum')
    if stop():return
    f=dest/'measures.csv.gz'
    if not f.exists():
        b=nsc(query(d.assign(sig=d.formal)),timeout=228)
        if not b.startswith(b'mjd,ra,dec') or b.count(b'\n')>=3000:raise ValueError(b[:88])
        write(f,b)
    z=timed(pd.read_csv(f),ex)
    print('individual detections',len(z),flush=True)
    if not len(z):return
    u=d.set_index('expnum').loc[z.expnum]
    z['gap']=AS*norm(vec(z.ra,z.dec)-vec(u.pra,u.pdec))
    print(z.nsmallest(10,'gap')[['objectid','expnum','mjd','gap','V','flags']].round(3).to_string(index=False),flush=True)
def pixels():
    v,y,a=initial()
    f=dest/'images'
    f.mkdir(exist_ok=True)
    for r in a.sort_values(['sep','formal']).head(4).itertuples():
        if stop():return
        b=SimpleNamespace(name='spot'+str(r.expnum),ra=r.pra,dec=r.pdec,mjd=r.mid)
        try:expose(f,b,92)
        except (ValueError,requests.RequestException) as e:
            print(str(e)[:96],flush=True)
            if getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
        time.sleep(110)
if __name__=='__main__':omissions();lookup();deeper();pixels()
