"""Extend anonymous pairs to longer within-night motions in the original NSC catalogs."""
from decam_motion import *
from known import Catalog
from daily_next import root as latest
folder=area/'trails'
def measure(q,e):
    p=vec(q.ra,q.dec)
    t=q.mjd.to_numpy()
    V=q.V.to_numpy()
    visit=q.expnum.to_numpy()
    tree=cKDTree(p)
    index=pd.Index(q.id)
    results=[]
    keys=set()
    for row in e.itertuples():
        i=index.get_loc(row.id1)
        j=index.get_loc(row.id2)
        x0=vec(row.ra,row.dec)
        idx=np.asarray(tree.query_ball_point(x0,55/AS))
        ok=(abs(t[idx]-row.mjd)<.31)&(abs(V[idx]-row.V)<1.08)
        idx=idx[ok]
        if len(idx)<3:continue
        h=(t[idx]-row.mjd)*24
        pos=AS*(p[idx]-x0)@basis(x0)[:2].T
        vel=np.array([row.vx,row.vy])
        origin=np.zeros(2)
        for step in range(3):
            gap=norm(pos-origin-h[:,None]*vel)
            limit=(.35+.25*abs(h)/max(.3,row.lever)) if step==0 else .43
            ix=np.argsort(gap)
            ix=ix[(gap<limit)[ix]]
            if len(ix)<3:break
            ix=ix[np.unique(visit[idx[ix]],return_index=True)[1]]
            if len(ix)<3 or i not in idx[ix] or j not in idx[ix]:break
            dh=h[ix]-h[ix].mean()
            lever=norm(dh)
            vel=(dh@pos[ix])/(lever*lever)
            origin=pos[ix].mean(axis=0)-h[ix].mean()*vel
        else:
            used=idx[ix]
            err=norm(pos[ix]-origin-h[ix,None]*vel)
            if err.max()>.36 or np.ptp(V[used])>1.30 or np.ptp(h[ix])<.15:continue
            ids=' '.join(sorted(q.id.to_numpy()[used]))
            if ids in keys:continue
            keys.add(ids)
            ra,dec=lonlat(unit(p[used].mean(axis=0)))
            results.append(dict(ids=ids,n=len(used),mjd=t[used].mean(),ra=ra,dec=dec,V=np.median(V[used]),dV=np.ptp(V[used]),
                 hours=np.ptp(h[ix]),speed=norm(vel),S=lever*norm(vel)/.17,vx=vel[0],vy=vel[1],
                 rms=np.sqrt(np.mean(err**2)),worst=max(err),field=row.field,lever=lever))
    return results
def run():
    folder.mkdir(exist_ok=True)
    ex=all_visits()
    groups=combined()
    fields=dict((tag,(path,r)) for tag,path,r in pointings())
    for tag,e in groups.groupby('field'):
        if (ROOT/'halt').exists() or (folder/'halt').exists():return
        flag=folder/(tag+'.json')
        if flag.exists():continue
        if tag in fields:
            path,r=fields[tag]
            q=collect([(tag,path,r)],ex)
        else:q=frame(int(tag[-2:]),ex)
        result=measure(q,e)
        b=pd.DataFrame(result)
        if len(b):
            b.to_csv(folder/(tag+'-sets.csv'),index=False)
            use=set(' '.join(b.ids).split())
            q[q.id.isin(use)][['id','ra','dec','V','mjd','expnum','filter','ndet']].to_csv(folder/(tag+'-data.csv'),index=False)
            print(tag,len(e),len(b),len(use),int(b.n.max()),flush=True)
        flag.write_text(json.dumps(dict(tag=tag,n=len(e),sets=len(b))))
def summarize():
    a=pd.concat([pd.read_csv(f) for f in sorted(folder.glob('*-sets.csv'))]).sort_values(['n','rms'],ascending=[False,True])
    b=pd.concat([pd.read_csv(f) for f in sorted(folder.glob('*-data.csv'))]).drop_duplicates('id')
    kept=[]
    seen=set()
    for i,r in a.reset_index(drop=True).iterrows():
        ids=set(r.ids.split())
        if len(ids-seen)<2:continue
        seen.update(ids)
        kept.append(i)
    m=a.reset_index(drop=True).loc[kept].copy()
    m['id']=np.arange(len(m))
    m['code']='W84'
    m['night']=m.mjd.astype(int)
    m.to_csv(folder/'selected.csv',index=False)
    b.to_csv(folder/'data.csv',index=False)
    print('sets',len(a),'selected',len(m),'nights',m.night.nunique(),'multiplicity',m.n.value_counts().to_dict(),flush=True)
    print(m.head(10)[['field','n','ra','dec','mjd','V','speed','hours','rms']].round(3))
if __name__=='__main__':run();summarize()
