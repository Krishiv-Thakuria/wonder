"""Propagate the Webb-compatible NT33 orbits to Gemini North epochs."""
from orbits import *
def propagate(v,jd,au,ra,dec):
    gm=v[:,1]*.667430
    a=v[:,2]
    r0=v[:,5:8];v0=v[:,8:11]
    r=np.linalg.norm(r0,axis=1)
    dt=(jd-2459920.098)*86400-(AU*au-D1)/299792.458
    # Universal two-body eccentric anomaly increment, valid for circular cases.
    n=np.sqrt(gm/a**3)
    ec=1-r/a
    es=(r0*v0).sum(axis=1)/np.sqrt(gm*a)
    m=np.remainder(n*dt+np.pi,2*np.pi)-np.pi
    z=m.copy()
    for _ in range(7):
        z-=(z-ec*np.sin(z)+es*(1-np.cos(z))-m)/(1-ec*np.cos(z)+es*np.sin(z))
    f=1-a/r*(1-np.cos(z))
    g=(m-z+np.sin(z))/n
    pos=f[:,None]*r0+g[:,None]*v0
    mat=axes(ra,dec)@axes(330.82005,20.98300).T
    return (pos@mat.T)[:,:2]*MAS/(au*AU)
def report(ecc):
    v=np.load('orbit'+str(ecc)+'.npz')['models']
    # Check agreement with the separate element-based forward propagation.
    check=propagate(v,2460621.814,39.50388,333.75796,22.26276)
    assert np.max(np.abs(check-v[:,11:13]))<.001
    june=propagate(v,2455007.056,37.554084,312.66438,14.83988)
    aug=propagate(v,2455049.964,37.302509,311.80523,14.84627)
    err=np.linalg.norm(june-[-90,-278],axis=1)
    ok=err<60
    print('case',ecc,'compatible June',ok.sum(),len(v),'within 30 mas',sum(err<30))
    print('periods days',np.quantile(v[ok,4],[.05,.5,.95]))
    print('Aug separation mas',np.quantile(np.linalg.norm(aug[ok],axis=1),[.05,.5,.95]))
    print('Aug <150mas',sum(np.linalg.norm(aug[ok],axis=1)<150))
    j=np.argmin(v[:,0]**2+err**2+np.sum((v[:,5:7]*MAS/D1-[-24,-241])**2,axis=1))
    print('illustrative state',v[j],'June,Aug',june[j],aug[j])
    # Compare angular agreement at fixed June separation. Angles are correlated.
    th=np.arange(0,360,5)*np.pi/180
    c=np.array([np.sum(np.linalg.norm(june-292*np.array([np.sin(t),np.cos(t)]),axis=1)<60) for t in th])
    print('direction counts',c.min(),np.median(c),c.max(),sum(c>=ok.sum()),len(c))
if __name__=='__main__':
    for e in [0.,.4]:report(e)
