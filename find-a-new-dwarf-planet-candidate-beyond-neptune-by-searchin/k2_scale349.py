"""Magnitude and size examples conditional on the unconfirmed 349 orbit."""
from k2_349 import *
def solve(groups):
    x=nominal().iloc[0]
    rows=[]
    for g in groups:
        d=pd.read_csv(target/(g+'-series.csv'))
        r=pd.read_csv(target/(g+'-flux.csv'))
        s=r.score.to_numpy()
        if not (np.all(np.diff(s)<0.) and s[0]>0.>s[-1]):
            print(g,'no crossing',flush=True)
            continue
        rows.append(dict(group=g,zero=np.interp(0.,-s,r.flux),gain=(s[0]-s[3])/12.,
                score=s[0],n=len(d),valid=int(r.n.iloc[0])))
    a=pd.DataFrame(rows)
    rate=(a.zero*a.gain**2).sum()/(a.gain**2).sum()
    k=25.15-2.5*np.log10(rate)
    h=k-5.*np.log10(x.r*x.rho)
    scale=1329.*10.**(-h/5.)
    print(a.round(3).to_string(index=False))
    print('rate',round(rate,3),'Kp',round(k,3),'H',round(h,3),'albedo for 400 km',round((scale/400)**2,4))
    table=[]
    for dc in [-.3,0.,.3]:
        for p in [.04,.08,.14]:
            table.append(dict(rate=rate,Kp=k,V0_minus_Kp=dc,H=h+dc,albedo=p,
                        D_km=1329.*10.**(-.2*(h+dc))/np.sqrt(p)))
    tab=pd.DataFrame(table)
    print(tab[tab.V0_minus_Kp==0.].round(3).to_string(index=False))
    return a,tab
if __name__=='__main__':
    a,b=solve('EFGHL')
    if '--save' in sys.argv:
        a.to_csv(target/'rates.csv',index=False)
        b.to_csv(target/'scales.csv',index=False)
