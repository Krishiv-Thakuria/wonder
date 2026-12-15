"""Revisit four separate oppositions with the individual ZTF alert photometry."""
from ztf_oppositions import *
from ztf_follow import photometry
from ztf_extra import cols
from sky import AS,norm,basis,vec,elements
from orbit import Fit
saved=Path('measurements')
def sample(stop=108,lower=40):
    stats=[];tracks=[];points=[]
    for i in range(stop):
        w=home/f'r{lower}'/f'{i:03d}'
        p=w/'stats.json'
        if not p.exists():continue
        s=json.loads(p.read_text())
        for k in ['hits','counts']:
            a=s.pop(k)
            for j,v in enumerate(a):s[k+str(j)]=v
        stats.append(s)
        if not s['fitted']:continue
        a=pd.read_csv(w/'seeds.csv.gz').assign(tile=i)
        b=pd.read_csv(w/'seed-points.csv').assign(tile=i)
        tracks.append(a)
        points.append(b)
    return pd.DataFrame(stats),pd.concat(tracks,ignore_index=True),pd.concat(points,ignore_index=True)
def live(stop=108):
    out=home/'r40'
    s,a,d=sample(stop)
    print('fields',len(s),'sets',len(a),'points',len(d),flush=True)
    ids=sorted(d.id.unique())
    group=[]
    for p in out.glob('*/measure.csv'):
        group.append(pd.read_csv(p))
    seen=set(pd.concat(group).oid) if group else set()
    need=[u for u in ids if u not in seen]
    if need:
        if (ROOT/'halt').exists() or (home/'stop').exists() or (root/'stop').exists():return
        v=photometry(need)
        for i,x in d[d.id.isin(need)].groupby('tile'):
            path=out/f'{i:03d}'/'measure.csv'
            t=v[v.oid.isin(x.id)].copy()
            if path.exists():t=pd.concat([pd.read_csv(path),t],ignore_index=True)
            t.to_csv(path,index=False)
        group.append(v)
    y=pd.concat(group,ignore_index=True).drop_duplicates(['oid','candid']).sort_values('mjd')
    return s,a,d,y[y.oid.isin(ids)].copy()
def assess(z,t,r):
    y=t[t.oid.isin(z.id)].sort_values('mjd').copy()
    assert len(y)==sum(z.ndet)
    assert y.candid.is_unique
    y['V']=y.magpsf+y.fid.map({1:-.43,2:.32,3:.55})
    g=Fit(z.mjd,site,z.ra,z.dec,.18,epoch=r.epoch,limits=(58000.,61600.)).solve(r[cols].to_numpy(float))
    rd=g.predict(y.mjd.to_numpy(),site)[0]
    v=vec(*rd.T)
    u=vec(y.ra,y.dec)
    dev=AS*norm(v-u)
    moves=[]
    for j,k in y.groupby('oid').indices.items():
        i,l=k[0],k[-1]
        B=basis(v[i])[:2].T
        actual=AS*(u[l]-u[i])@B
        expected=AS*(v[l]-v[i])@B
        moves.append([j,norm(actual),norm(expected),norm(actual-expected),actual@expected])
    b=pd.DataFrame(moves,columns=['oid','observed','expected','miss','dot'])
    f=Fit(y.mjd,site,y.ra,y.dec,.18,epoch=r.epoch,limits=(58000.,61600.)).solve(g.state)
    e=elements(f.state)
    return dict(n=len(y),span=np.ptp(y.mjd),r=e['r'],q=e['q'],a=e['a'],i=e['inc'],mean_rms=g.rms,rms=f.rms,
                maxdev=max(dev),motion=b.miss.max(),reverse=sum(b['dot']<0),dV=np.ptp(y.V),positive=sum(y.isdiffpos==1),
                H=y.V.median()-10*np.log10(e['r']))
def report(s,a,d,t):
    print('fields',len(s),'totals',s.drop(columns=['tile']).sum().to_dict(),flush=True)
    results=[]
    print('shared alerts',len(t)-t.candid.nunique(),flush=True)
    for j,r in a.drop_duplicates('ids').iterrows():
        z=d[(d.tile==r.tile)&d.id.isin(r.ids.split())].sort_values('mjd')
        assert len(z)==4 and z.year.nunique()==4
        if r.tile==0 and j:continue  # Show one representative Eris quartet.
        info=assess(z,t,r)
        results.append(dict(tile=r.tile,trial=j,**info))
    b=pd.DataFrame(results)
    print(b.round(3).to_string(index=False),flush=True)
    return b
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--stop',type=int,default=108)
    x=p.parse_args()
    report(*live(x.stop))
