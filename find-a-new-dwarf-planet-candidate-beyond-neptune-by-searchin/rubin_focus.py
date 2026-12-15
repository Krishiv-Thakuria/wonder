"""Follow the two-night December COSMOS motion below the initial flux cut."""
from rubin_return import *
from rubin_link import arc,elements,negative,cols
from orbit import Fit
from sky import SYSTEM,tdb,observer,basis,vec,norm,AS
from pathlib import Path

saved=Path('measurements')
names=[171303968269926538,171312759664279606]
def query(ra,dec,r,t,low=350):
    sql=request(SimpleNamespace(ra=ra,dec=dec,mjd=t),r).replace('l.psfflux>620',f'l.psfflux>{low}')
    d=fetch(sql).drop_duplicates('measurement_id')
    d=d[(~d.isnegative)&(~d.isdipole)&d.ra.notna()&d.dec.notna()].copy()
    if not len(d):return d
    d['utc']=Time(d.mjd.values,format='mjd',scale='tai').utc.mjd
    d['mag']=31.4-2.5*np.log10(d.psfflux)
    d['V']=d.mag+d.band.map({1:-.45,2:.32,3:.58,4:.72,5:.75,6:-1.1})
    return d.sort_values('utc').reset_index(drop=True)

def local():
    return query(149.36,2.43,.165,61375.)

def profile(a):
    radii=np.geomspace(28.,110.,960)
    vz=np.linspace(-.9,.9,13)[:,None]*np.sqrt(2*SYSTEM/radii)
    s,l,rms=a.profile(radii,vz)
    ok=negative(s)&(l<l.min()+13.)
    print('allowed',sum(ok),'rmin',min(norm(s[ok,:3])),'rmax',max(norm(s[ok,:3])),flush=True)
    return s[ok]

def inspect(d):
    u=d[d.oid.isin(names)]
    print('detections',len(d),'seed positions',len(u),u.groupby(u.utc.astype(int)).size().to_dict(),flush=True)
    a=arc(u)
    a.sig[:]=.12
    st=profile(a)
    from season_fifth import predict
    other=d[~d.oid.isin(names)].copy()
    keep=[]
    for day,q in other.groupby(other.utc.astype(int)):
        t=q.utc.values
        obs=observer(t,'X05')
        sky=vec(q.ra,q.dec)
        u=tdb(t)
        from scipy.spatial import cKDTree
        mid=[len(t)//2]
        p=predict(st,u[mid]-a.epoch,obs[mid])[0][:,0]
        dist,k=cKDTree(p).query(sky)
        best=np.full(len(q),np.inf)
        r=np.zeros(len(q))
        for j in np.flatnonzero(dist*AS<100.):
            v=predict(st,u[j:j+1]-a.epoch,obs[j:j+1])[0][:,0]
            err=AS*norm(v-sky[j])
            best[j]=err.min()
            r[j]=norm(st[err.argmin(),:3])
        print(day,'rows',len(q),'min',round(best.min(),3),'inside',sum(best<5),flush=True)
        y=q.assign(sep=best,range0=r)
        keep.append(y[y.sep<15])
    z=pd.concat(keep,ignore_index=True)
    z.to_csv(area/'extra.csv',index=False)
    d[d.oid.isin(names)].to_csv(area/'initial.csv',index=False)
    print(z.nsmallest(24,'sep')[['oid','utc','V','sep','range0','band','templateflux','ssobjectid']].round(4).to_string(index=False),flush=True)

if __name__=='__main__':inspect(local())
