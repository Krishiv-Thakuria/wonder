"""Test R209 with six later PS1 exposures at new dates and the NSC candidate pairs."""
from decam_panpaths import *
archive=Path('measurements')/'galactic-follow'
days=[56501,56512,56516]
def capture_test():
    archive.mkdir(exist_ok=True)
    (archive/'cuts').mkdir(exist_ok=True)
    for day in days:
        name='pan-plan.csv' if day==56501 else f'forecast-{day}.csv'
        a=pd.read_csv(where/name)
        b=a[a.day==day].copy()
        for key in b.key:
            src=where/'cuts'/(key+'.gz')
            shutil.copyfile(src,archive/'cuts'/src.name)
        b.to_csv(archive/name,index=False)
def fixed(x,m):
    t=np.array([a.t for a in x])
    rd,c,_=m.predict(t,'F51')
    rng=np.random.default_rng(4011)
    phi=rng.uniform(0,2*np.pi,2048)
    shifts=np.r_[np.zeros((1,2)),rng.uniform(5,17,len(phi))[:,None]*np.column_stack([np.cos(phi),np.sin(phi)])]
    values=np.column_stack([sample(a,a.w.all_world2pix(unproject(shifts,q),0)) for a,q in zip(x,rd)])
    ok=np.isfinite(values[0])
    # Compare precisely the same usable exposure set at every offset.
    v=np.clip(values[:,ok],-4,4)
    w=np.array([np.clip(a.expected*(10**(-.4*.73) if a.r.band=='g' else 1.),1,4) for a in x])[ok]
    matched=(v@w)/norm(w)
    good=np.isfinite(matched[1:])
    z=matched[1:][good]
    print('fixed',ok.sum(),'score',round(matched[0],3),'above',sum(z>=matched[0]),'of',len(z))
    return dict(used=sum(ok),score=matched[0],above=sum(z>=matched[0]),controls=len(z))
def plan(path):
    frames=[]
    rows=[]
    for day in days:
        x=holds(day,path,False)
        frames+=x
        for name in ['short','long']:
            f=solution(name)
            q=scores(x,f)
            z=dict(day=day,label=name,n=len(x),scan=np.nan)
            if q:z.update(scan=q['peak'],along=q['along'],across=q['across'])
            rows.append(z)
    stats=[]
    for name in ['short','long']:
        stats.append(dict(label=name,**fixed(frames,solution(name))))
    return pd.DataFrame(rows),pd.DataFrame(stats)
def linked(d,records):
    u=sources().set_index('id',drop=False)
    g=solution('short')
    results=[]
    seen=set()
    for r in records.itertuples():
        ix=tuple(sorted([r.first,r.other],key=lambda i:u.loc[i,'mjd']))
        if ix in seen:continue
        seen.add(ix)
        b=add(d,u.loc[list(ix)])
        f=correct2(b,g.state,g.epoch)
        v=elements(f.state)
        row=dict(one=ix[0],two=ix[1],rms=f.rms,r=v['r'],q=v['q'],e=v['e'],worst=max(norm(f.res)))
        for n,k in enumerate(ix):
            t=b[b.id==k]
            z=correct2(b[b.id!=k],g.state,g.epoch)
            sky,cov,_=z.predict(t.mjd.to_numpy(),'W84')
            row[f'omit{n}']=AS*norm(vec(*sky[0])-vec(t.ra.iat[0],t.dec.iat[0]))
            row[f'error{n}']=np.sqrt(np.linalg.eigvalsh(cov)[0,-1])
        results.append(row)
    a=pd.DataFrame(results)
    print('separate pairs',len(a))
    print(a.round(4).to_string(index=False))
    return a
def check(live,full=False):
    if live:capture_test()
    a,b=plan(archive)
    print(a.round(3).to_string(index=False))
    d=base()
    s=compare_links(d,days,archive)
    if full:
        from decam_panlinks import run_scan
        run_scan()
        actual=pd.read_csv(where/'more.csv')
        expected=pd.read_csv(archive/'links.csv')
        assert set(zip(actual['first'],actual.other))==set(zip(expected['first'],expected.other))
    if live:
        m=pd.concat([pd.read_csv(p) for p in [where/'more.csv',where/'next-more.csv'] if p.exists()],ignore_index=True)
        m.to_csv(archive/'links.csv',index=False)
    h=linked(d,pd.read_csv(archive/'links.csv'))
    for key,r in dict(search=a,control=b,possible=s,joint=h).items():
        path=archive/(key+'.csv')
        if live:r.to_csv(path,index=False)
        else:
            u=pd.read_csv(path)
            np.testing.assert_allclose(r.select_dtypes('number'),u.select_dtypes('number'),atol=.005,rtol=1.e-4,equal_nan=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--all',action='store_true')
    a=p.parse_args()
    check(a.freeze,a.all)
