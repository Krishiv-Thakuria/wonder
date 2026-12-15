"""Locate bright Distant.txt positive controls in Stripe 82 during 1998–2008."""
from known import Catalog
from sky import AS,DATA,norm,vec,tdb,observer,lonlat
from stripe_api import folder,np,pd


def run():
    cat=Catalog()
    mag=np.array([float(l[8:13]) if l[8:13].strip() else 100 for l in (DATA/'Distant.txt').read_text().splitlines() if len(l)>103])
    t=np.arange(51000.,54790.,7.)
    o=observer(t,'645')
    rows=[]
    for k,b in enumerate(tdb(t)):
        p=cat.approx(b,o[k])
        ra,dec=lonlat(p)
        ra=(ra+180.)%360-180
        elong=np.sum(p*o[k],axis=1)
        mask=(abs(dec)<1.17)&(ra>-46)&(ra<58)&(elong>.22)&(mag<9)
        for j in np.flatnonzero(mask):
            m=cat.M[j]+(b-cat.t[j])*cat.n[j]
            u=m
            for _ in range(12):u-=(u-cat.e[j]*np.sin(u)-m)/(1-cat.e[j]*np.cos(u))
            r=cat.a[j]*(1-cat.e[j]*np.cos(u))
            v=mag[j]+5*np.log10(r*(r-elong[j]))
            if v>22.75 or r<27:continue
            rows.append(dict(name=cat.name[j],idx=j,mjd=t[k],ra=ra[j],dec=dec[j],V=v,r=r,H=mag[j]))
    a=pd.DataFrame(rows)
    a.to_csv(folder/'controls.csv',index=False)
    b=a.groupby('name').agg(obs=('mjd','size'),ra=('ra','median'),dec=('dec','median'),V=('V','min'),H=('H','min'),r=('r','mean'))
    print(b[b.obs>=4].sort_values('V').head(20).round(3).to_string(),flush=True)


if __name__=='__main__':run()
