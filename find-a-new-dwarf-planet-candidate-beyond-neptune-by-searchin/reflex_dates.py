"""Fit all pairs of other nights selected by a measured Rubin angular velocity."""
from reflex_return import *
from rubin_link import screen,arc,predict,tdb,elements,cols
from rubin_opfit import evaluate
from itertools import combinations
def pool(x,d):
    b=d[(abs(d.utc-x.mjd)>.45)&(abs(d.V-x.mag)<1.22)].copy()
    k=norm(vec(b.ra,b.dec)-vec(x.ra,x.dec))*AS
    b=b[k<4+abs(b.utc-x.mjd)*24*min(8,205./max(24.,x.rmin-6)+.3)]
    return screen(x,b) if len(b) else b
def test(x,d):
    anchor=d[d.oid==int(x['name'])]
    y=pool(x,d)
    print('device',x.name,x['name'],len(anchor),'partners',len(y),'dates',y.utc.astype(int).nunique(),flush=True)
    p=pd.concat([anchor,y],ignore_index=True).sort_values('utc')
    p.to_csv(out/f'{x.name}-partners.csv',index=False)
    ctr=0;retained=0
    paths=[]
    tested=set()
    if len(anchor)<2 or len(y)<2:return [],0,0
    t,ix=np.unique(d.utc.to_numpy(),return_inverse=True)
    o=observer(t,'X05')
    v=vec(d.ra,d.dec)
    # Limit very crowded nights to the 12 most compatible positions.
    days=[z.nsmallest(12,'score') for k,z in y.groupby(y.utc.astype(int))]
    for left,right in combinations(days,2):
        if (ROOT/'halt').exists() or (out/'stop').exists():raise SystemExit
        for i in left.index:
            for j in right.index:
                pair=d.loc[[i,j]]
                if abs(pair.V.diff().iloc[-1])>1.2:continue
                b=pd.concat([anchor,pair],ignore_index=True).sort_values('utc')
                m=arc(b)
                ctr+=1
                z=m.grid(330,13)
                if z is None:continue
                state,loss,rms,lo,hi=z
                if rms>.19 or loss>len(b)*3.9:continue
                retained+=1
                rd=predict(state[None,:],tdb(t)-m.epoch,o)[0][0]
                err=AS*norm(v-rd[ix])
                u=d.assign(delta=err)
                u=u[(err<.56)&(abs(u.V-x.mag)<1.25)].sort_values('delta').drop_duplicates('visit').sort_values('utc')
                ids=set(u.measurement_id)
                if len(u)<5 or not set(b.measurement_id)<=ids or frozenset(ids) in tested:continue
                tested.add(frozenset(ids))
                n=arc(u)
                q=n.grid(800,21)
                if q is None:continue
                s,loss,rms,lo,hi=q
                if rms>.19:continue
                e=elements(s)
                H=u.V.median()-10*np.log10(e['r'])
                score=dict(key=x.name,ids=' '.join(u.measurement_id.astype(str)),n=len(u),nights=u.utc.astype(int).nunique(),
                      days=np.ptp(u.utc),rms=rms,r=e['r'],lo=lo,hi=hi,H=H,loss=loss,epoch=n.epoch,
                      **dict(zip(cols,s)))
                paths.append(score)
    return paths,ctr,retained
def one(i,g):
    x=g.loc[i]
    d=gather(x)
    matches,n,r=test(x,d)
    w=dict(index=i,tests=n,initial=r,fits=len(matches))
    if matches:
        a=pd.DataFrame(matches).sort_values(['n','rms'],ascending=[False,True])
        a.to_csv(out/f'{i}-sets.csv',index=False)
        ids=set(map(int,' '.join(a.ids).split()))
        d[d.measurement_id.isin(ids)].to_csv(out/f'{i}-points.csv',index=False)
        print(a[['n','nights','days','rms','r','lo','hi','H']].head(5).round(4).to_string(index=False),flush=True)
        sols=[]
        for j,z in a.head(8).iterrows():
            u=d[d.measurement_id.isin(list(map(int,z.ids.split())))].copy()
            try:
                f,t=evaluate(u,z[cols].to_numpy(float),z.epoch)
                e=elements(f.state)
                info=dict(j=j,ids=z.ids,epoch=z.epoch,n=len(u),days=z.days,rms=f.rms,hold=t.hold.max(),
                          H=u.V.median()-10*np.log10(e['r']),**e,**dict(zip(cols,f.state)))
                sols.append(info)
                print('gravity',i,j,'n',len(u),'r,a,H,rms,hold',np.round([info[k] for k in ['r','a','H','rms','hold']],4),flush=True)
            except (ValueError,np.linalg.LinAlgError) as exc:print('issue',str(exc)[:80],flush=True)
        if sols:pd.DataFrame(sols).to_csv(out/f'{i}-gravity.csv',index=False)
    print(w,flush=True)
    (out/f'{i}.done').write_text(json.dumps(w))
def run(minutes):
    end=time.monotonic()+minutes*60
    a=pd.read_csv(out/'groups.csv',dtype={'name':str})
    while True:
        for p in sorted(out.glob('*.json')):
            if (ROOT/'halt').exists() or (out/'stop').exists():return
            if p.with_suffix('.done').exists():continue
            one(int(p.stem),a)
        if time.monotonic()>=end:return
        time.sleep(33)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=int,default=0)
    run(p.parse_args().minutes)
