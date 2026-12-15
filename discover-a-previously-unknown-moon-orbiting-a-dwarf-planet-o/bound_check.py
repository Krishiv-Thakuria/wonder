"""Integrate illustrative ellipses directly with solar tides and reconstruct sky coordinates."""
from september import *
def check(ecc):
    a=np.load(f'orbit{ecc}.npz')['models']
    june=propagate(a,2455007.056,37.554084,312.66438,14.83988)
    aug=propagate(a,2455049.964,37.302509,311.80523,14.84627)
    sep=propagate(a,jd,dist/AU,331.24567,22.03284)
    q=(norm(june-[-53,-229])<100)&(norm(aug)<150)&(norm(sep)<150)
    j=np.argmin(np.where(q,a[:,0]**2+norm(a[:,5:7]*MAS/D1-[-24,-241])**2+norm(june-[-53,-229])**2,np.inf))
    row=a[j]
    mu=.66743*row[1]
    y0=np.r_[primary,row[5:11]]
    def solar(p):return -1.32712440018e11*p/np.linalg.norm(p)**3
    def deriv(t,y):
        p=y[:3];r=y[6:9]
        return np.r_[y[3:6],solar(p),y[9:],solar(p+r)-solar(p)-mu*r/norm(r)**3]
    print('initial state',row,flush=True)
    for t,dates,mats,ds,expected in [(tj,[delta,augt,tj],[mat,augm,jmat],[dist,augd,dj],[sep[j],aug[j],june[j]]),(DT,[DT],[rot],[D2],[row[11:13]])]:
        sol=solve_ivp(deriv,[0,t],y0,method='DOP853',rtol=1.e-12,atol=1.e-15,dense_output=True)
        assert sol.success
        rr=norm(sol.y[6:9].T)
        energy=.5*norm(sol.y[9:].T)**2-mu/rr
        print('r min/max km',rr.min(),rr.max(),'energy max m2/s2',energy.max()*1e6,flush=True)
        for dt,m,d,z in zip(dates,mats,ds,expected):
            r=m@sol.sol(dt)[6:9]
            xy=r[:2]*MAS/(d+r[2])
            print('day',round(dt/86400,2),'full',xy,'two body',z,'difference mas',norm(xy-z),flush=True)
if __name__=='__main__':
    for e in [0.,.4]:check(e)
