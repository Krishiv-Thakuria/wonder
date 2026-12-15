"""Survey other Rubin deep fields for nights suited to an inter-night search."""
from rubin_return import *
from types import SimpleNamespace
import time,json
deep=base/'deep_fields'
centers_deep=[(35.65,-4.75),(53.125,-28.10),(9.45,-44.),(58.9,-49.31),(63.6,-47.6)]
def centers():
    for x,y in centers_deep:
        yield x,y,.205
    for k in [0,1,2,3,4]:
        x,y=centers_deep[k]
        for dy in (0,.62,-.62):
            for dx in (0,.62,-.62):
                yield round(x+dx/np.cos(np.radians(y)),6),round(y+dy,6),.465

def sample(i,lo,hi,floor=1480):
    ra,dec,r=list(centers())[i]
    sql=request(SimpleNamespace(ra=ra,dec=dec,mjd=61080.),r)
    sql=sql.replace('61000.000000 AND 61160.000000',f'{lo:.6f} AND {hi:.6f}').replace('l.psfflux>620',f'l.psfflux>{floor}')
    d=fetch(sql)
    if len(d)>=129999:raise ValueError('truncated')
    if not len(d):return d
    d=d.drop_duplicates('measurement_id')
    d=d[(d.ssobjectid.fillna(0)==0)&(~d.isnegative)&(~d.isdipole)&d.ra.notna()&d.dec.notna()].copy()
    if not len(d):return d
    d['utc']=Time(d.mjd.to_numpy(),format='mjd',scale='tai').utc.mjd
    d['mag']=31.4-2.5*np.log10(d.psfflux)
    d['V']=d.mag+d.band.map({1:-.45,2:.32,3:.58,4:.72,5:.75,6:-1.1})
    return d

def run(start,stop,floor,old):
    deep.mkdir(exist_ok=True,parents=True)
    nfail=0
    for lo,hi in ([(60910.,61065.)] if old else [(61270.,61390.)]):
        for i in range(start,stop):
            if (ROOT/'halt').exists() or (base/'stop').exists() or (deep/'stop').exists():return
            if sum(f.stat().st_size for f in base.glob('*.gz'))>335e6:return
            mark=deep/f'{i}-{int(lo)}-{floor}.json'
            if mark.exists():continue
            try:
                print('cone',i,list(centers())[i],lo,hi,flush=True)
                d=sample(i,lo,hi,floor)
                nights=d.utc.astype(int).value_counts().to_dict() if len(d) else {}
                visits=d.groupby(d.utc.astype(int)).visit.nunique().to_dict() if len(d) else {}
                info=dict(i=i,lo=lo,hi=hi,floor=floor,n=len(d),nights=nights,visits=visits)
                mark.write_text(json.dumps(info))
                print('result',i,len(d),len(nights),list(nights.items())[:7],flush=True)
                nfail=0
            except Exception as e:
                print(type(e).__name__,str(e)[:110],flush=True)
                nfail+=1
                if nfail>=3 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
            time.sleep(40+65*nfail)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=5)
    p.add_argument('--floor',type=int,default=1480)
    p.add_argument('--old',action='store_true')
    a=p.parse_args()
    run(a.start,a.stop,a.floor,a.old)
