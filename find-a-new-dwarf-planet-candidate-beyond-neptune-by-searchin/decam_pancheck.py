"""Reconstruct the 2013 Pan-STARRS1 measurements from the archived warp cutouts."""
from decam_predict13 import *
def check():
    raw=pd.read_csv(pack/'pan-plan.csv')
    print('inputs',raw.groupby('kind').size().to_dict())
    d=verify()
    x=[a for a in images(pack,training,True) if .5<a.ksum<1.5]
    scores,vecs,values=measure_prior(d,x,controls=1024)
    s,e=model()
    q=detect(d,x,s,e)
    np.testing.assert_allclose(q[['ra','dec','peak']],pd.read_csv(pack/'centroids.csv')[['ra','dec','peak']],rtol=0,atol=.00001)
    z=q[q.day.isin([56474,56486,56488])]
    g=fit(d,z,s,e)
    f=fit(d,z,s,e,True)
    a=pd.read_csv(pack/'forecasts.csv')
    for name,m in [('short',g),('long',f)]:
        v=solution(name)
        np.testing.assert_allclose(v.state,m.state,rtol=.0001,atol=.0001)
        u,c,_=m.predict(a.mjd.to_numpy(),'F51')
        delta=AS*norm(vec(*u.T)-vec(a[name+'ra'],a[name+'dec']))
        print(name,'maximum replay error',max(delta))
        assert max(delta)<.025
    return q,g,f
if __name__=='__main__':check()
