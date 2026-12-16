"""Compare nominal CANFind rows with MPC Distant orbits at the reported detections."""
from canfind_rate import *
from known import Catalog
from proximity import state
from orbit import Fit
from sky import dot,lonlat
def compare(q):
    c=Catalog()
    out=[]
    for r in q.itertuples():
        name,approx=c.near(r.mjd,'W84',r.ra,r.dec,1)[0]
        a=dict(id=r.id,body=name,approx=approx)
        if approx<270.:
            k=np.flatnonzero(c.name==name).item()
            f=Fit([r.mjd-.01,r.mjd,r.mjd+.01],'W84',[r.ra]*3,[r.dec]*3,.2,epoch=c.t[k])
            p,_,rho=f.evaluate(state(c,k),f.t,f.obs)
            u=basis(f.v[1])[:2].T
            dx,dy=AS*(p[1]-f.v[1])@u
            vx,vy=AS*(p[2]-p[0])@u/.48
            a.update(dxnom=dx,dynom=dy,dist=rho[1],vxnom=vx,vynom=vy,sep=np.hypot(dx,dy),dv=np.hypot(vx-r.vx,vy-r.vy))
        out.append(a)
    x=q.merge(pd.DataFrame(out),on='id')
    print('within 1"/3"/30"',[(d,sum(x.sep<d),x[x.sep<d].body.nunique()) for d in [1,3,30]])
    print(x[['id','body','ra','mjd','sep','vx','vy','vxnom','vynom','dist','span']].head(15).round(3).to_string(index=False))
    y=x[~(x.sep<3.)]
    print('other',len(y),'snr over 10',sum(y.snr>10))
    print(y[['id','measid','mjd','V','span','nmeas','vx','vy','snr','lo','hi','hmin','loss','approx']].head(20).round(3).to_string(index=False))
    return x
if __name__=='__main__':
    q=pd.read_csv(folder/'projected.csv.gz')
    compare(q[q.open]).to_csv(folder/'nominal.csv',index=False)
