"""Search reserved September pixels along the August profile in distance and radial speed."""
from decam_endpointstack import *

def test(w):
    s=pd.read_csv(w/'astrometry'/'family.csv')
    z=plan(w)
    p=w/'forecast'
    q=z[(z.night>58724)&z.expnum.apply(lambda n:(p/f'{n}.fits').exists())].sort_values('mid')
    if not len(q):return
    t=q.mid.to_numpy()
    u=predict(s[statecols].to_numpy(),tdb(t)-s.epoch.iloc[0],observer(t,'W84'))[0]
    # The profile optimizes rather than marginalizes angular velocity.
    # Include small common angular deviations in the September search.
    offsets=np.mgrid[-4.:4.01:.25,-4.:4.01:.25].reshape(2,-1).T
    offsets=offsets[norm(offsets)<=4.]
    values=[]
    for j,r in enumerate(q.itertuples()):
        g=response(p,r,u[:,j],offsets)
        values.append(g)
    data=np.stack(values)
    score=np.mean(np.clip(data,-5.5,6.),axis=0)
    v=np.unravel_index(np.nanargmax(score),score.shape)
    print('best',score[v],'r',s.r.iloc[v[0]],'shift',offsets[v[1]],'images',q.expnum.tolist(),flush=True)
    print('values',np.round(data[:,v[0],v[1]],3))
    i=np.flatnonzero(norm(offsets)==0)[0]
    k=np.nanargmax(score[:,i])
    print('fixed',s.r.iloc[k],score[k,i],np.round(data[:,k,i],3))
    dist=AS*norm(u[:,0]-vec(q.pra.iloc[0],q.pdec.iloc[0]))
    print('separation',min(dist),max(dist),'best direction',lonlat(u[v[0],0]),flush=True)
    # Freeze local maxima in distinct sky positions to permit independent tests.
    order=np.nan_to_num(score,nan=-100)
    rows=[]
    dx=AS*((u[:,0]-vec(q.pra.iloc[0],q.pdec.iloc[0]))@basis(vec(q.pra.iloc[0],q.pdec.iloc[0]))[:2].T)
    xy=dx[:,None]+offsets
    for j in range(6):
        a,b=np.unravel_index(np.argmax(order),order.shape)
        rows.append(dict(k=a,r=s.r.iloc[a],H=s.H.iloc[a],mean=score[a,b],dx=offsets[b,0],dy=offsets[b,1],
                         east=xy[a,b,0],north=xy[a,b,1],**dict(zip(q.expnum.astype(str),data[:,a,b]))))
        order[norm(xy-xy[a,b])<2.2]=-100.
    b=pd.DataFrame(rows)
    print(b.round(3).to_string(index=False))
    return b
if __name__=='__main__':test(area/'4'/'106231_13010'/'broad')
