"""Predict every other VST pointing and check Legacy Surveys for persistent light."""
from vst_blind import *
from stripe_deep import analyze

def repeat(key,im=False,freeze=False):
    a=survey()
    w=base/f'field{key}'
    if not (w/'fits.csv').exists():return
    d=pd.read_csv(w/'measured.csv').set_index('id',drop=False)
    f=pd.read_csv(w/'fits.csv')
    print('field',key,'fits',len(f),flush=True)
    if im:
        parts=[]
        for u in d.reset_index(drop=True).itertuples():
            if (ROOT/'halt').exists() or (base/'stop').exists():return
            start=time.monotonic()
            try:
                b=analyze(u)
                if len(b):
                    print(u.id,'sn',b.sn.round(1).tolist(),'sep',b.sep.round(2).tolist(),flush=True)
                    parts.append(b)
            except Exception as e:
                print(type(e).__name__,str(e)[:80],flush=True)
                if any(str(k) in str(e)[:10] for k in [401,403,429]):return
            if time.monotonic()-start>1:time.sleep(17)
        if parts:pd.concat(parts,ignore_index=True).to_csv(w/'deep.csv',index=False)
        return
    t=a.mjd.values
    days,idx=np.unique(t.astype(int),return_inverse=True)
    tt=days+.5
    obs=earth(tt)
    allpoints=vec(a.s_ra,a.s_dec)
    rows=[]
    for j,r in f.iterrows():
        b=d.loc[r.ids.split()]
        g=Fit(b.mjd,site,b.ra,b.dec,.22,epoch=r.epoch,limits=(t.min()-6,t.max()+4)).solve(r[cols].values.astype(float))
        at=g.g.integrate(g.state,g.epoch,t.min()-6,t.max()+4)
        x=at(tt)[:,:3]-obs
        x=at(tt-norm(x)/C)[:,:3]-obs
        p=a[norm(unit(x)[idx]-allpoints)*AS<3600].copy()
        pos,c,_=g.predict(p.mjd.values,site)
        v=vec(*pos.T)
        xy=AS*np.einsum('nij,nj->ni',basis(allpoints[p.index])[:,:2],v-allpoints[p.index])
        for k,(i,r0) in enumerate(p.iterrows()):
            if max(abs(xy[k]))>1944:continue
            q=dict(case=j,tile=i,dp_id=r0.dp_id,mjd=r0.mjd,ra=pos[k,0],dec=pos[k,1],
                edge=max(abs(xy[k]))/3600,sigma=np.sqrt(np.linalg.eigvalsh(c[k])[-1]),
                margin=r0.abmaglim+offset[r0['filter'][0]]-r.V,used=i in b.tile.values)
            if available(r0):
                m,sha=extract(a,i)
                sep=AS*norm(vec(m.ra,m.dec)-v[k])
                l=sep.argmin()
                q.update(sep=sep[l],id=m.id.iloc[l],mag=m.V.iloc[l],sha=sha)
            rows.append(q)
    table=pd.DataFrame(rows)
    table.to_csv(w/'other.csv',index=False)
    print(table.reindex(columns=['case','tile','mjd','edge','sigma','margin','used','sep','id','mag']).round(3).head(24).to_string(index=False),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('keys',nargs='+',type=int)
    p.add_argument('--images',action='store_true')
    args=p.parse_args()
    for i in args.keys:repeat(i,args.images)
