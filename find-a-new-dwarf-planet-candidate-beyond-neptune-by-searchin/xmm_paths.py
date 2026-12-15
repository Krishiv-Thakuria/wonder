"""Characterize recovered paths near XMM-LSS and compare with published positions."""
from rubin_dec_link import *
import hashlib,requests
from sky import DATA,C,unit,tdb,earth,observer
from fetch import sources
from astropy.time import Time
from pathlib import Path
xmm=wide/'xmm'
def update():
    xmm.mkdir(exist_ok=True,parents=True)
    p=xmm/'Distant.txt'
    if not p.exists():
        r=requests.get(sources['Distant.txt'],timeout=(25,120))
        r.raise_for_status()
        if not 1.e6<len(r.content)<9.e6 or b'<html' in r.content:raise ValueError('unexpected response')
        p.write_bytes(r.content)
    print('Distant hash',hashlib.sha256(p.read_bytes()).hexdigest(),flush=True)
    return Catalog(xmm)

def read(key,k=0):
    w=wide/f'{k:03d}-0'
    rows=pd.read_csv(w/'visits.csv.gz')
    fit=pd.read_csv(w/'fits.csv')
    d=rows[rows.case==key].sort_values('utc').reset_index(drop=True)
    return d,fit[fit.case==key].iloc[0]

def force(d,r,w=.0011):
    g=Fit(d.utc,'X05',d.ra,d.dec,.15,epoch=r.epoch,limits=(55000.,61800.))
    start=r[cols].to_numpy(float)
    return limited(g,start,sigma=w) if w else g.solve(start)

def summarize(d,r,k):
    print('key',k,len(d),d.utc.astype(int).nunique(),'span',np.ptp(d.utc),'median',d.V.median(),flush=True)
    for w in (None,.0022,.0011,.0004):
        f=force(d,r,w)
        e=elements(f.state)
        rhat=unit(f.state[:3])
        sig_r=np.sqrt(rhat@f.cov[:3,:3]@rhat)
        _,_,dist=f.predict(d.utc.values,'X05')
        H=np.median(d.V-5*np.log10(e['r']*dist))
        p=(1329./400*10**(-.2*H))**2
        print('sigma',w,'rms',round(f.rms,4),'r',round(e['r'],4),round(sig_r,4),
             'a',round(e['a'],2),'e',round(e['e'],4),'H',round(H,3),'max albedo 400',round(p,4),flush=True)
    for i in range(2):
        mask=d.utc.astype(int).isin(sorted(d.utc.astype(int).unique())[i::2])
        a=force(d[mask],r)
        y=at(a,d[~mask])
        print('alternate',len(y),'rms',np.mean(y.dist**2)**.5,'worst',y.dist.max(),flush=True)
    return force(d,r)

def screen_paths():
    cat=update()
    path=ROOT/'update/itf-x05.csv.gz'
    itf=pd.read_csv(path) if path.exists() else pd.DataFrame(columns=['mjd','ra','dec'])
    if not path.exists():print('Optional X05 isolated table absent')
    for k in (0,1):
        d,r=read(k)
        f=summarize(d,r,k)
        for v in [d.iloc[0],d.iloc[len(d)//2],d.iloc[-1]]:
            print('nearest',v.utc,cat.near(v.utc,'X05',v.ra,v.dec,2))
        z=itf[itf.mjd.between(61200,61390)].rename(columns={'mjd':'utc'})
        if len(z):
            y=at(f,z)
            print('ITF',len(y),min(y.dist),sum(y.dist<2.),flush=True)
        times=np.array([60980.,61030.,60640.,58660.,56900.,56540.])
        co,c,_=f.predict(times,'W84')
        print('predictions',np.c_[times,co,np.sqrt(np.linalg.eigvalsh(c))].round(3),flush=True)
if __name__=='__main__':screen_paths()
