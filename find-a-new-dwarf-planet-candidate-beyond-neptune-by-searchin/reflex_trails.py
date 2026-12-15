"""Search for rapid motion through the older positions used in a distant orbit."""
from reflex_further import *
from itertools import combinations
def motion(q,r):
    h=(q.mjd.to_numpy()-r.mjd)*24
    v=AS*(vec(q.ra,q.dec)-vec(r.ra,r.dec))@basis(vec(r.ra,r.dec))[:2].T
    dv=abs(q.V.to_numpy()-r.V)
    sel=np.flatnonzero((abs(h)>.009)&(abs(h)<4.5)&(norm(v)<130*abs(h)+.6)&(dv<1.08))
    seen=set()
    for j in sel[np.argsort(-abs(h[sel]))]:
        if abs(h[j])<.036:continue
        vel=v[j]/h[j]
        if not (8.<norm(vel)<128.):continue
        ok=np.flatnonzero((abs(h)<4.5)&(norm(v-h[:,None]*vel)<.55)&(dv<1.12))
        if len(ok)<3:continue
        y=q.iloc[ok].copy()
        if r.id not in set(y.id) or y.expnum.nunique()!=len(y) or np.ptp(y.V)>1.32:continue
        ids=tuple(sorted(y.id))
        if ids in seen:continue
        seen.add(ids)
        t=h[ok]-np.mean(h[ok])
        z=v[ok]-np.mean(v[ok],axis=0)
        w=t@z/(t@t)
        residual=norm(z-t[:,None]*w)
        if max(residual)>.29 or norm(w)<8:continue
        pred=norm(v[ok]-h[ok,None]*vel)
        yield dict(anchor=r.id,other=q.id.iat[j],n=len(y),span=np.ptp(t),speed=norm(w),vx=w[0],vy=w[1],
                   rms=np.sqrt(np.mean(residual**2)),worst=max(pred),dv=np.ptp(y.V),ids=' '.join(ids))
def check(k,ex):
    w=dest/f'{k:02d}'
    a=pd.read_csv(w/'fits.csv')
    b=pd.read_csv(w/'positions.csv')
    b=b[(b.code=='W84')&b.trial.isin(a.trial)].copy()
    src=all_points(k,ex)
    v=vec(src.ra,src.dec)
    tree=cKDTree(v)
    paths=[]
    for r in b.drop_duplicates('id').itertuples():
        ix=tree.query_ball_point(vec(r.ra,r.dec),600/AS)
        q=src.iloc[ix].sort_values('mjd')
        for rec in motion(q,r):
            paths.append(rec)
    z=pd.DataFrame(paths)
    if len(z):
        z=z.sort_values(['n','span','rms'],ascending=[False,False,True]).drop_duplicates('anchor')
        z.to_csv(w/'trails.csv',index=False)
        src[src.id.isin(' '.join(z.ids).split())].to_csv(w/'streaks.csv',index=False)
    for size in [3,4,5]:
        bad=z[z.n>=size].anchor if len(z) else []
        groups=b[b.id.isin(bad)].trial
        print(k,'length',size,'anchors',len(bad),'of',b.id.nunique(),'affected',groups.nunique(),'of',len(a),flush=True)
    if len(z):print(z.head(4)[['anchor','n','span','speed','rms','worst']].round(3).to_string(index=False),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tiles',nargs='+',type=int)
    ex=all_visits()
    for k in p.parse_args().tiles:
        if (ROOT/'halt').exists() or (dest/'stop').exists():break
        check(k,ex)
