"""Compare individual alerts with a fixed orbit, including detections already identified."""
from rubin_yc import *
from rubin_patch import fetch,request
from types import SimpleNamespace
from astropy.time import Time
from rubin_return import ROOT,base
import time

def alerts(g,lo,hi):
    t=np.linspace(lo,hi,20)
    p,c,r=g.predict(t,'X05')
    x,y=p.mean(axis=0)
    radius=max(.045,round(np.max(AS*norm(vec(*p.T)-vec(x,y)))/3600.+.01,3))
    assert radius<.87
    print('prediction',lo,hi,x,y,radius,'major',np.sqrt(np.linalg.eigvalsh(c)[:,1]).max(),flush=True)
    text=request(SimpleNamespace(ra=x,dec=y,mjd=61080.),radius)
    text=text.replace('61000.000000 AND 61160.000000',f'{lo:.6f} AND {hi:.6f}').replace('l.psfflux>620','l.psfflux>330')
    d=fetch(text)
    print('records',len(d),flush=True)
    if not len(d):return d
    d=d.drop_duplicates('measurement_id').copy()
    d['utc']=Time(d.mjd.values,format='mjd',scale='tai').utc.mjd
    d['mag']=31.4-2.5*np.log10(d.psfflux)
    d['V']=d.mag+d.band.map({1:-.45,2:.32,3:.58,4:.72,5:.75,6:-1.1})
    return d

def latest():
    a,b,s,t=read()
    g=solve(a,t[cols].to_numpy(float),t.epoch)
    for lo,hi in [(61355.,61390.),(61312.,61355.),(61140.,61190.),(61190.,61225.)]:
        if (ROOT/'halt').exists() or (base/'stop').exists():return
        d=alerts(g,lo,hi)
        if len(d):
            z=at(g,d)
            h=z[z.dist<6.].copy()
            print('hits',len(h),'within .6',sum(h.dist<.6),'days',h.utc.astype(int).nunique(),flush=True)
            if len(h):
                print(h[['utc','band','V','dist','ssobjectid']].head(3).round(3).to_string(index=False),flush=True)
                h.to_csv(area/f'yc-{int(lo)}.csv',index=False)
        time.sleep(32)

def blind():
    a,b,f,g=tests()
    rows=[]
    for lo,hi in [(61020.,61047.),(61047.,61089.),(61089.,61141.),(61141.,61208.),(61355.,61390.)]:
        for i in range(9):
            if (ROOT/'halt').exists() or (base/'stop').exists():return
            mark=area/f'{i}-{int(lo)}.json'
            assert mark.exists(),mark
            d=query_epoch(i,lo,hi)
            if not len(d):continue
            y=at(f,d)
            z=y[y.dist<5.]
            if len(z):rows.append(z)
        print('through',hi,'total',sum(map(len,rows)),flush=True)
    for p in sorted(area.glob('patch-*.csv.gz')):
        y=at(f,pd.read_csv(p))
        z=y[y.dist<5.]
        if len(z):rows.append(z)
    d=pd.concat(rows,ignore_index=True).drop_duplicates('measurement_id')
    print('close',len(d),'overlap',sum(d.measurement_id.isin(b.measurement_id)),'nights',d.utc.astype(int).nunique(),flush=True)
    d.to_csv(area/'yc-local.csv',index=False)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--local',action='store_true')
    if p.parse_args().local:blind()
    else:latest()
