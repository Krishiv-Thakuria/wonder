"""Collect the mixed-pointing search and replay the five common image tests."""
from four_mixed import *
from four_chip import replay
saved=Path('measurements')
def freeze(cap,limit,tag):
    home=folder(cap)
    stats=[]
    results=[]
    observed=[]
    for i in range(limit):
        w=home/f'{i:03d}'
        s=json.loads((w/'stats.json').read_text())
        item={k:v for k,v in s.items() if k not in ('hits','counts','tiles')}
        item.update(tiles=' '.join(s['tiles']))
        for name in ['hits','counts']:
            item.update({name+str(j):v for j,v in enumerate(s[name])})
        stats.append(item)
        if s['results']:
            v=pd.read_csv(w/'check.csv')
            assert len(v)==s['results']
            results.append(v)
            observed.append(pd.read_csv(w/'members.csv'))
    for suffix,a in [('totals',pd.DataFrame(stats)),('paths',pd.concat(results)),('points',pd.concat(observed))]:
        a.to_csv(saved/f'{tag}-{suffix}.csv',index=False)
def load(tag):
    return [pd.read_csv(saved/f'{tag}-{k}.csv') for k in ['totals','paths','points']]
def run(tag):
    s,a,b=load(tag)
    print('groups',len(s),'distinct cones',len(set(' '.join(s.tiles).split())))
    print('totals',s.drop(columns=['tiles','i','seconds']).sum().to_dict())
    assert int(s.results.sum())==len(a) and sum(a.members)==len(b)
    for _,r in a.iterrows():
        u=b[b.ref==r.ref].sort_values('mjd')
        g=fit(u,r)
        assert abs(g.rms-r.rms)<.0005
        f,p=weight(g,u)
        assert abs(p-r.p)<.001
        if p<=.05:continue
        print('passed',r.ref,'r',round(r.r,3),'rms',round(g.rms,3),'p',round(p,4),'hold',round(r.hold,3),flush=True)
    print('remainder',sum(a.p>.05),'nearest extra',min(a.closest),'best normalized extra',min(a.zmin))
    return a,b
def pixels(a,b,exp,freeze=False):
    home=folder(8950)/'045'
    if freeze:
        d=pd.read_csv(home/'common.csv')
        d=d[d.expnum==exp].copy()
        data=[]
        for key in d.ref:
            p=home/key/f'pixel-{exp}.csv'
            if p.exists():data.append(pd.read_csv(p).assign(ref=key))
            else:assert (home/key/f'{exp}.miss').exists()
        x=pd.concat(data,ignore_index=True)
        z=d[['ref','expnum','mid','ra0','dec0','sigma','margin','gap','depth95','fwhm','exptime']].merge(x,how='left',on='ref')
        z.to_csv(saved/f'mixed-{exp}.csv',index=False)
    z=pd.read_csv(saved/f'mixed-{exp}.csv')
    assert set(z.ref)==set(a.ref[(a.p>.05)&(a.group==45)])
    for _,v in z.iterrows():
        d=b[b.ref==v.ref].sort_values('mjd')
        r=a[a.ref==v.ref].iloc[0]
        f=fit(d,r)
        p,c,_=f.predict([v.mid],site)
        assert AS*norm(vec(*p[0])-vec(v.ra0,v.dec0))<.005
        print('independent',v.ref,'gap',v.gap,'chip',v.chip,flush=True)
        if pd.notna(v.chip):replay(int(v.expnum),(d,f),'-'+v.ref)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--no-image',action='store_true')
    p.add_argument('--tag',default='mixed')
    p.add_argument('--cap',default=8950,type=int)
    p.add_argument('--limit',default=52,type=int)
    a=p.parse_args()
    if a.freeze:freeze(a.cap,a.limit,a.tag)
    x,y=run(a.tag)
    if not a.no_image:pixels(x,y,601765,a.freeze)
