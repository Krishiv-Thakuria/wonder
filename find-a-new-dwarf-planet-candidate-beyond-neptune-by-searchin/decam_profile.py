"""Bound-state support and prospective brightness of the three-night sequences."""
from decam_triangle_test import *
def limits(z):
    c=arc(z)
    # Work in line-of-sight position rather than inverse range. The
    # tangential velocity and position are optimized at each grid point.
    best,loss,rms,lo,hi=c.grid(6500,45)
    e=elements(best)
    return rms,lo,hi,e['r'],e['q'],e['inc'],z.V.median()-5*np.log10(hi*(hi-1))
def run():
    m,b,c,d,a,p=load_all()
    for k,h in a[a.nights==3].groupby('seed'):
        q=p[p.seed==k]
        w=b.loc[m.loc[k].ids.split()]
        for i,r in h.iterrows():
            u=q[q.id.isin([r['first'],r.second])]
            z=pd.concat([w,u],ignore_index=True).sort_values('mjd')
            print('grid',k,i,np.round(limits(z),4),flush=True)
        if k==259:
            v=q[q.id.isin(set(h['first'])|set(h.second))]
            y=pd.concat([w,v],ignore_index=True).sort_values('mjd')
            print('all',k,np.round(limits(y),4),flush=True)
            assert len(y)==6
            for uid in v.id:
                use=y.id!=uid
                x=arc(y[use])
                s,loss,rms,lo,hi=x.grid(6500,45)
                t=y[~use].mjd.to_numpy()
                exp=predict(s[None,:],tdb(t)-x.epoch,observer(t,'W84'))[0][0]
                print('omit',uid,'miss',AS*norm(exp-vec(y[~use].ra,y[~use].dec)),flush=True)
if __name__=='__main__':run()
