"""Check the 7/11-field Galactic search, resolving shared exposures and dates."""
from decaps_verify import *
from pathlib import Path
from pan_search import model as solve
from collections import Counter
from sky import elements
directions=['run-07-13900','groups-07-14700','groups-11-16800']
dest=Path('measurements')
def freeze():
    specs={}
    tables=dict(hits=[],orbits=[],positions=[])
    for scope in directions:
        w=strip/scope
        specs[scope]=json.loads((w/'stats.json').read_text())
        for k in tables:
            a=pd.read_csv(w/(k+'.csv'),dtype={'expnum':str,'id':str})
            if k=='positions':a=a[['id','mjd','ra','dec','V','expnum','filter','field','tile','fracflux_avg','snr_avg']+[j for j in ['frac','snr','minutes'] if j in a]]
            tables[k].append(a.assign(scope=scope))
    (dest/'decaps-search.json').write_text(json.dumps(specs,indent=2)+'\n')
    for k,b in tables.items():
        pd.concat(b,ignore_index=True).to_csv(dest/f'decaps-{k}.csv.gz',index=False,compression={'method':'gzip','mtime':0})
def check(scope,all_cases=False):
    spec=json.loads((dest/'decaps-search.json').read_text())[scope]
    def load(k):
        z=pd.read_csv(dest/f'decaps-{k}.csv.gz',dtype={'expnum':str,'id':str})
        return z[z.scope==scope].copy()
    t=load('hits')
    n=t.groupby('control').size().reindex(range(9),fill_value=0).to_numpy()
    assert n.tolist()==spec['hits'] and t.sep.max()<1.05 and t.dv.max()<.91 and t.delta.min()>.6
    a=load('orbits')
    b=load('positions').set_index('id')
    assert len(a)==spec['results'] and b.index.is_unique
    print(scope,'positions',spec['timed'],'predictions',spec['tests'],'hits',n.tolist(),'fits',len(a),
          'under 1',sum(a.hold<1),'best q>20',round(a[a.q>20].hold.min(),3),flush=True)
    seen=Counter()
    for _,r in a.iterrows():
        d=b.loc[r.ids.split()].sort_values('mjd')
        assert len(d)==r.members and d.mjd.astype(int).nunique()==r.nights
        ex=Counter(v for x in d.expnum for v in x.split())
        duplicate=sorted(k for k,v in ex.items() if v>1)
        if duplicate:print('shared frames',r.trial,duplicate,flush=True)
        seen.update(d.index)
        if not all_cases and min(a.rms)!=r.rms and r.hold>=1.:continue
        bounds=(54500.,61800.)
        g=solve(d,r,bounds,site)
        assert abs(g.rms-r.rms)<.0002
        dev=[]
        for day in np.unique(d.mjd.astype(int)):
            mask=d.mjd.astype(int)==day
            part=d[mask]
            z=solve(d[~mask],r,bounds,site)
            rd=z.predict(part.mjd.values,site)[0]
            dev.extend(AS*norm(vec(*rd.T)-vec(part.ra,part.dec)))
        assert abs(max(dev)-r.hold)<.01+.0001*r.hold,(r.trial,max(dev),r.hold)
        e=elements(g.state)
        if r.hold<1 or r.rms==min(a.rms):
            print(int(r.trial),len(d),r.nights,'r',round(e['r'],3),'q',round(e['q'],3),'i',round(e['inc'],2),
                  'H',round(r.H,2),'RMS',round(g.rms,4),'held',round(max(dev),3),flush=True)
    print('unique inputs',len(seen),'reused',sum(v>1 for v in seen.values()),flush=True)
    return {tuple(sorted(x.split())) for x in a.ids}
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--all',action='store_true')
    args=p.parse_args()
    if args.freeze:freeze()
    records=[check(s,args.all) for s in directions]
    print('distinct sets across runs',len(set.union(*records)))
