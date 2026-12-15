"""Search the latest COSMOS epoch for moving sequences with an earlier counterpart."""
from rubin_stream import *
from sky import unit
from scipy.spatial import cKDTree
from pathlib import Path

area=base/'return'
def cones():
    for x,y in [(0.,0.),(-.65,0.),(.65,0.),(0.,.65),(0.,-.65),(-.65,.65),(.65,.65),(-.65,-.65),(.65,-.65)]:
        yield 150.1+x,2.1+y,.48

def query_epoch(i,low,high,floor=1250):
    ra,dec,r=list(cones())[i]
    sql=request(SimpleNamespace(ra=ra,dec=dec,mjd=61080.),r)
    sql=sql.replace('61000.000000 AND 61160.000000',f'{low:.6f} AND {high:.6f}').replace('l.psfflux>620',f'l.psfflux>{floor}')
    assert f'BETWEEN {low:.6f} AND {high:.6f}' in sql
    d=fetch(sql)
    if not len(d):return d
    d=d.drop_duplicates('measurement_id')
    d=d[(d.ssobjectid.fillna(0)==0)&(~d.isnegative)&(~d.isdipole)&d.ra.notna()&d.dec.notna()].copy()
    if not len(d):return d
    d['utc']=Time(d.mjd.values,format='mjd',scale='tai').utc.mjd
    d['mag']=31.4-2.5*np.log10(d.psfflux)
    d['V']=d.mag+d.band.map({1:-.45,2:.32,3:.58,4:.72,5:.75,6:-1.1})
    return d

def run(stop,recent=False,cache_mb=165):
    area.mkdir(exist_ok=True)
    nfail=0
    for low,high in [(61355.,61390.),(61020.,61047.),(61047.,61089.),(61089.,61141.),(61141.,61208.)]:
        if recent and low<61300:break
        for i in range(stop):
            if (ROOT/'halt').exists() or (base/'stop').exists() or (area/'stop').exists():return
            if sum(p.stat().st_size for p in base.glob('*.gz'))>cache_mb*1e6:return
            mark=area/f'{i}-{int(low)}.json'
            if mark.exists():continue
            try:
                print('cone',i,low,high,flush=True)
                d=query_epoch(i,low,high)
                days=d.utc.astype(int).value_counts().to_dict() if len(d) else {}
                info=dict(i=i,low=low,high=high,n=len(d),days=days)
                mark.write_text(json.dumps(info))
                print(info,flush=True)
                nfail=0
            except Exception as e:
                print(type(e).__name__,str(e)[:140],flush=True)
                nfail+=1
                if getattr(getattr(e,'response',None),'status_code',0) in (401,403,429) or nfail>=3:return
            time.sleep(32+20*nfail)

def get(late):
    sets=[]
    for file in sorted(area.glob('*.json')):
        a=json.loads(file.read_text())
        if not a['n'] or (a['low']>61300)!=late:continue
        sets.append(query_epoch(a['i'],a['low'],a['high']))
    return pd.concat(sets,ignore_index=True).drop_duplicates('measurement_id').sort_values('utc').reset_index(drop=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--stop',type=int,default=9)
    p.add_argument('--recent',action='store_true')
    p.add_argument("--cache-mb",type=int,default=165)
    a=p.parse_args()
    run(a.stop,a.recent,a.cache_mb)
