"""Test each admissible merged/unmerged 2014 extension in later DECam seasons."""
from decam_later import *
from decam_may import curve
def sample(d,x):
    q=d[['ra','dec','mjd','V']].copy()
    q.loc[len(q)]=[x.ra,x.dec,x.mid,x.rmag+.3]
    return q
def predict_other(d,b,u,live):
    t,ix=np.unique(u.mjd.to_numpy(),return_inverse=True)
    v=vec(u.ra,u.dec)
    print('held-out comparison',len(u),'times',len(t),flush=True)
    rows=[]
    status=[]
    selected=set()
    for j,x in b.iterrows():
        if (ROOT/'halt').exists() or (target/'stop').exists():return
        q=sample(d,x)
        f=correct(q,x[cols].to_numpy(float),x.epoch)
        e=elements(f.state)
        status.append(dict(id=x.id,epoch=x.epoch,rms=f.rms,worst=norm(f.res).max(),**e,**dict(zip(cols,f.state))))
        if e['e']>=1 or f.rms>.145:continue
        rd,cov,_=f.predict(t,'W84')
        w=vec(*rd.T)
        near=norm(w[ix]-v)*AS
        ids=np.flatnonzero(near<115.)
        if not len(ids):continue
        tang=AS*np.einsum('nij,nj->ni',basis(w)[:,:2,:][ix[ids]],v[ids]-w[ix[ids]])
        off=norm(tang[:,None,:]-offsets)
        for k in range(len(offsets)):
            z=off[:,k].argmin()
            i=ids[z]
            selected.add(i)
            h=u.iloc[i]
            rows.append(dict(id=x.id,other=h.id,mid=x.mid,mjd=h.mjd,control=k,sep=off[z,k],V=h.V,
                  major=np.sqrt(np.linalg.eigvalsh(cov[ix[i]])[-1]),r=e['r'],q=e['q'],rms=f.rms))
    g=pd.DataFrame(status)
    s=pd.DataFrame(rows)
    if live:
        u.iloc[sorted(selected)].to_csv(saved/'later.csv',index=False)
        g.to_csv(saved/'stripfits.csv',index=False)
        s.to_csv(saved/'choices.csv',index=False)
    else:
        ref=pd.read_csv(saved/'stripfits.csv')
        assert list(g.id)==list(ref.id)
        np.testing.assert_allclose(g[['rms','r']],ref[['rms','r']],rtol=.001,atol=.001)
        alt=pd.read_csv(saved/'choices.csv')
        assert list(s.other)==list(alt.other)
        np.testing.assert_allclose(s.sep,alt.sep,atol=.05)
    print('refits',len(g),'elliptic',sum(g.e<1),'retained',sum((g.e<1)&(g.rms<=.145)),flush=True)
    if not len(s):return
    for a in [1,2,4,10,20]:
        print('nearest within',a,s[s.sep<a].groupby('control').size().reindex(range(9),fill_value=0).tolist())
    print('nominal closest',s[s.control==0].nsmallest(7,'sep').round(4).to_string(index=False),flush=True)
    return s
def run(count,live):
    d=verify()
    curve(d)
    if live:
        h=matching(count)
        h.to_csv(saved/'strip.csv',index=False)
        u=pd.read_csv(target/'window-positions.csv.gz')
        u=u[(u.mjd>57000)&(abs(u.V-22.8)<1.15)].reset_index(drop=True)
        np.savez_compressed(saved/'visits.npz',id=u.id.to_numpy(dtype='S18'),ra=u.ra.to_numpy(),dec=u.dec.to_numpy(),
                V=u.V.to_numpy(),mjd=u.mjd.to_numpy(),expnum=u.expnum.to_numpy())
    else:
        with np.load(saved/'visits.npz') as raw:
            u=pd.DataFrame({k:raw[k].astype(str) if k=='id' else raw[k] for k in raw.files})
    b=screen(d,pd.read_csv(saved/'strip.csv'))
    second(b)
    return predict_other(d,b,u,live)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',type=int)
    a=p.parse_args()
    run(a.freeze,bool(a.freeze))
