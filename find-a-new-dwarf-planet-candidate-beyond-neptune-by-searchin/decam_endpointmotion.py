"""Compare moving and stationary fits within one September observing sequence."""
from decam_endpointheld import *
def directions(w,a):
    a=a[a.night==58753].reset_index(drop=True)
    v=vec(a.ra,a.dec)
    center=unit(v.mean(axis=0))
    z=AS*(v-center)@basis(center)[:2].T
    dt=(a.mid.max()-a.mid.min())*24
    diff=z[a.mid.argmax()]-z[a.mid.argmin()]
    print('baseline hours',round(dt,4),'displacement',np.round(diff,3),'rate',np.round(diff/dt,3))
    offsets=np.mgrid[-16:17,-16:17].reshape(2,-1).T*.1
    offsets=offsets[norm(offsets)<=1.6]
    factors=np.arange(-8,17)/8.
    u=unit(center+(factors[:,None,None]*z[None,:,:])@basis(center)[:2]/AS)
    x=np.stack([response(w/'forecast',r,u[:,k],offsets) for k,r in a.iterrows()])
    c=np.clip(x,-5.,6.)
    rows=[]
    for label,y in [('all',c),('reserved',c[a.reserved.to_numpy()])]:
        score=y.mean(axis=0)
        j=np.argwhere(norm(offsets)==0)[0,0]
        for k,f in enumerate(factors):
            m=score[k].argmax()
            rows.append(dict(selection=label,n=len(y),factor=f,center=score[k,j],maximum=score[k,m],
                             dx=offsets[m,0],dy=offsets[m,1]))
        h=pd.DataFrame([r for r in rows if r['selection']==label])
        print(h[h.factor.isin([-1.,0.,1.])|(h.maximum==h.maximum.max())].round(4).to_string(index=False))
    return pd.DataFrame(rows)
if __name__=='__main__':
    w=area/'4'/'106231_13010'/'broad'
    a,z=sample(w)
    directions(w,a)
