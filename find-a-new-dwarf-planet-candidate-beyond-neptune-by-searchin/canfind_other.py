"""Search external seasons along the thin predicted sky strips, before fitting any new positions."""
from canfind_span import *
base=folder/'extra-47561'
def regions():
    return [(57474,57479),(57865,57866),(57486,57488),(57845,57846),(57160,57161),(56419,56421),(57812,57818),(57839,57841),(58250,58255),(58517,58520),(58539,58540),(58190,58191)]
def limits(s,t):
    u=predict(s[statecols].to_numpy(),tdb(t)-s.epoch.iloc[0],observer(t,'W84'))[0]
    a,b=lonlat(u)
    x=np.ravel(a);y=np.ravel(b)
    ra=(x.min()+x.max())/2
    dec=(y.min()+y.max())/2
    k=np.polyfit(x-ra,y-dec,1)[0]
    b=y-dec-k*(x-ra)
    return ra,dec,k,np.max(np.hypot(x-ra,y-dec))+.015,b.min()-.011,b.max()+.011
def query(s,d,i,j):
    z=d[d.night.between(i,j-1)]
    t=np.array([z.mjd.min(),z.mjd.max()+.005])
    ra,dec,k,r,lo,hi=limits(s,t)
    print('region',i,j,len(z),np.round([ra,dec,k,r,lo,hi],4),flush=True)
    return ('select id,ra,dec,mjd,ndet,deltamjd,raerr,decerr,gmag,rmag,imag,zmag,vrmag,gerr,rerr,ierr,zerr,vrerr,flags,asemi,bsemi,fwhm from nsc_dr2.object where '
        f'q3c_radial_query(ra,dec,{ra:.7f},{dec:.7f},{r:.7f}) and mjd between {t[0]-.03:.6f} and {t[1]+.03:.6f} '
        f'and dec-({dec:.7f})-({k:.7f})*(ra-{ra:.7f}) between {lo:.7f} and {hi:.7f} '
        'and deltamjd<.39 and flags<=7 and ndet<=17 and least(gmag,rmag,imag,zmag,vrmag) between 21.35 and 25.5 limit 60000')
def live():
    s=pd.read_csv(base/'family.csv')
    d=pd.read_csv(base/'visits.csv')
    for i,j in regions():
        out=base/f'other-{i}.csv.gz'
        if out.exists():continue
        if (ROOT/'halt').exists() or (folder/'stop').exists():return
        q=query(s,d,i,j)
        raw=nsc(q,timeout=200)
        if not raw.startswith(b'id,ra,dec') or raw.count(b'\n')>=60000:raise ValueError(raw[:130])
        write(out,raw)
        print('rows',raw.count(b'\n')-1,flush=True)
        time.sleep(98)
if __name__=='__main__':live()
