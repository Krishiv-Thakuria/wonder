"""Evaluate the held-out positions for NSC associations selected on R209 alone."""
from decam_panblind import *
from decam_panlinks import base,correct2,near,add,sources
def family(d):
    g=solution('short')
    u=sources()
    u=u[u.mjd<57000]
    y=near(g,u)
    for i,r in y.iterrows():
        b=add(d,y.loc[[i]])
        f=correct2(b,g.state,g.epoch)
        if elements(f.state)['e']<1:
            yield r.id,r.V,f
def compare_links(d,days,directory=where):
    frames=[f for day in days for f in holds(day,directory,False)]
    t=np.array([a.t for a in frames])
    g=solution('short')
    u=vec(*g.predict(t,'F51')[0].T)
    b=basis(u)[:,:2,:]
    data=[]
    for name,mag,f in family(d):
        rd,cov,r=f.predict(t,'F51')
        dx=AS*np.einsum('nij,nj->ni',b,vec(*rd.T)-u)
        values=np.array([sample(x,x.w.all_world2pix(pos[None,:],0))[0] for x,pos in zip(frames,rd)])
        score=sum(np.nan_to_num(np.clip(values,-4.,4.)))/np.sqrt(max(1,sum(np.isfinite(values))))
        row=dict(id=name,V=mag,rms=f.rms,r=elements(f.state)['r'],score=score)
        for k,z in enumerate(values):row[f'v{k}']=z
        for day in days:
            ok=(t.astype(int)==day)
            if ok.any():row[f'd{day}']=dx[ok,0].mean()
        data.append(row)
    a=pd.DataFrame(data)
    print('times',t,flush=True)
    print(a.sort_values('score',ascending=False).round(3).to_string(index=False))
    return a
if __name__=='__main__':compare_links(base(),[56501,56512,56516])
