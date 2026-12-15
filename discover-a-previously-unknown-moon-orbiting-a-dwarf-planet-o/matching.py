"""Broad MAST pointing / ephemeris crossmatch, using generous parallax margins."""
from track import *
import time,json
def box(collection,lo,hi,x,y,r):
    filters=[dict(paramName='obs_collection',values=[collection])]
    for key,mn,mx in [('s_ra',x.min()-r,x.max()+r),('s_dec',y.min()-r,y.max()+r),('t_min',lo,hi)]:
        filters.append(dict(paramName=key,values=[dict(min=float(mn),max=float(mx))]))
    req=dict(service='Mast.Caom.Filtered',params=dict(columns='obs_id,target_name,proposal_id,instrument_name,t_min,s_ra,s_dec',filters=filters),format='json',pagesize=10000,page=1)
    path=Path('data')/f'cross{collection}{int(lo)}.json'
    if not path.exists():
        raw=subprocess.check_output(['curl','-fsS','--max-time','90','--retry','2','https://mast.stsci.edu/api/v0/invoke','--data-urlencode','request='+json.dumps(req)])
        d=json.loads(raw)
        assert 'data' in d and len(d['data'])<10000,str(d)[:160]
        path.write_bytes(raw)
        time.sleep(5)
    return json.loads(path.read_bytes())['data']
def run(collection):
    a=track()
    a[:,0]-=2400000.5
    start=0 if collection=='HST' else 7670
    r=.16 if collection=='HST' else .19
    results=[]
    for i in range(start,len(a)-1,365):
        t,x,y=a[i:i+366].T
        rows=box(collection,t[0],t[-1],x,y,r)
        print(collection,int(t[0]),len(rows),flush=True)
        for row in rows:
            dt=row['t_min']
            d=3600*np.hypot((row['s_ra']-np.interp(dt,t,x))*np.cos(np.deg2rad(row['s_dec'])),row['s_dec']-np.interp(dt,t,y))
            results.append((float(d),row['obs_id'],row['target_name'],row['instrument_name']))
    print('nearest',sorted(results)[:3])
    print('within',collection,'cut',sum(d<r*3600 for d,*_ in results),'of',len(results))
    for v in sorted(results):
        if v[0]<r*3600:print('match',*v)
if __name__=='__main__':
    run('JWST')
    run('HST')
