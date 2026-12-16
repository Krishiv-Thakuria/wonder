"""Look for separated fragments of a moving image during dense DECam sequences."""
from north_fields import *
from sky import tdb,observer,basis,unit,lonlat,SYSTEM
import time, requests
store=ROOT/'fragments'
def sequences(ex):
    # Use a hemisphere-independent sky grid to identify long stares with small dithers.
    x=ex[(ex.exptime>=39)&(ex.fwhm<1.88)&(ex.depth95>21.85)&(abs(ex.elat)<43)&(ex.nmeas>3800)].reset_index(drop=True)
    u=vec(x.ra,x.dec)
    t=x.mjd.to_numpy()
    night=(t-.6).astype(int)
    v=np.c_[u,night*.1]
    tree=cKDTree(v)
    points=np.unique(np.rint(v*155).astype(int),axis=0,return_index=True)[1]
    r=tree.query_ball_point(v[points],.74*3600/AS)
    other=cKDTree(u)
    rows=[]
    for k,b in zip(points,r):
        if len(b)<15 or np.ptp(t[b])<1.18/24:continue
        m=unit(u[b].mean(axis=0))
        ra,dec=lonlat(m)
        z=x.iloc[b]
        # Favor additional nearby visits and earlier or later years in reach.
        p=other.query_ball_point(m,5.4*3600/AS)
        d=t[p]-np.mean(t[b])
        yrs=np.floor((d+120)/365.25).astype(int)
        seasons=len(np.unique(yrs))
        if seasons<3:continue
        close=(abs(d)>.48)&(abs(d)<54)&(norm(u[p]-m)<1.5*3600/AS)
        near=len(np.unique(night[np.asarray(p)[close]]))
        score=(1+.52*np.log1p(near))*(1+.22*seasons)*np.exp(-abs(x.elat[k])*.024)
        score*=np.clip(z.depth95.median()-21.,.7,2.9)*np.log1p(min(len(b),65))*np.sqrt(24*np.ptp(t[b]))
        rows.append(dict(ra=ra,dec=dec,night=night[k],lat=x.elat[k],gal=x.glat[k],depth=z.depth95.median(),count=len(b),hours=24*np.ptp(t[b]),near=near,years=seasons,score=score))
    a=pd.DataFrame(rows).sort_values('score',ascending=False)
    take=[]
    for i,t in a.iterrows():
        if len(take):
            q=a.loc[take]
            if np.min(AS*norm(vec(q.ra,q.dec)-vec(t.ra,t.dec)))<4100:continue
        take.append(i)
    return a.loc[take].reset_index(drop=True)
def schedule(ex):
    store.mkdir(exist_ok=True)
    f=store/'stares.csv'
    if not f.exists():sequences(ex).to_csv(f,index=False)
    return pd.read_csv(f)
if __name__=='__main__':
    d=schedule(all_visits())
    print(len(d))
    print(d.head(30).round(2).to_string())

bands={'g':-.43,'r':.30,'i':.54,'z':.68,'vr':.1}
def query(t,r):
    cols=','.join(k+y for k in bands for y in ['mag','err'])
    return (f'select id,ra,dec,mjd,deltamjd,ndet,flags,fwhm,asemi,bsemi,{cols} from nsc_dr2.object where '
      f'q3c_radial_query(ra,dec,{t.ra:.8f},{t.dec:.8f},{r:.6f}) and mjd between {t.night+.6} and {t.night+1.6} '
      'and deltamjd<.455 and ndet<=78 and flags<=3 and fwhm between .39 and 2.66 and bsemi>.50*asemi '
      'and least(gmag,rmag,imag,zmag,vrmag) between 16.0 and 24.78 '
      'and least(gerr,rerr,ierr,zerr,vrerr) between .0001 and .265 limit 88000')
def live(ids):
    d=schedule(all_visits())
    failures=0
    for i in ids:
        t=d.iloc[i]
        w=store/str(i)
        f=w/'raw.csv.gz'
        if f.exists():continue
        for r in [.81,.48,.265]:
            if (ROOT/'halt').exists() or (store/'stop').exists():return
            try:
                print('asking',i,t.night,t.ra,t.dec,r,flush=True)
                b=nsc(query(t,r),timeout=230)
                if not b.startswith(b'id,ra,dec'):raise ValueError(b[:90])
                n=b.count(b'\n')-1
                print('entries',i,n,flush=True)
                if n<88000:
                    write(f,b)
                    (w/'radius').write_text(str(r)+'\n')
                    failures=0
                    time.sleep(116)
                    break
            except (ValueError,requests.RequestException) as err:
                print('failure',i,str(err)[:90],flush=True)
                failures+=1
                if getattr(getattr(err,'response',None),'status_code',None) in (401,403,429) or failures>=3:return
            time.sleep(150)
        if sum(f.stat().st_size for f in store.glob('*/raw.csv.gz'))>95e6:return
