"""Inspect sky coverage for the March TNO by distance before searching isolated detections."""
from decam_march import *
import requests,time
from sky import elements,basis
from season_fifth import refine,negative
from scipy.spatial import cKDTree
def windows():
    s=pd.read_csv(w/'refit.csv.gz')
    e=pd.read_csv(w/'visits.csv')
    t=e.mjd.to_numpy()+e.exptime.to_numpy()/172800.
    u=predict(s[statecols].to_numpy(),tdb(t)-s.epoch.iloc[0],observer(t,'W84'))[0]
    sep=AS*norm(u-vec(e.ra,e.dec))
    rows=[]
    for i,r in e.iterrows():
        a=s[sep[:,i]<3880]
        if not len(a):continue
        rows.append(dict(expnum=r.expnum,mjd=r.mjd,n=len(a),lo=a.r.min(),hi=a.r.max(),hmin=a.H.min(),hmax=a.H.max()))
    print(pd.DataFrame(rows).round(3).to_string(index=False))
    return e,s
def collect(e,radius=1.085):
    for night,d in e.groupby('night'):
        if (ROOT/'halt').exists() or (w/'stop').exists():return
        dest=w/f'night-{night}.csv.gz'
        if dest.exists():continue
        c=d.drop_duplicates('expnum')
        terms=[]
        for r in c.itertuples():
            terms.append(f'q3c_radial_query(ra,dec,{r.ra:.8f},{r.dec:.8f},{radius:.5f})')
        sql=('select id,ra,dec,mjd,deltamjd,ndet,flags,gmag,rmag,imag,zmag,vrmag,asemi,bsemi,fwhm,class_star from nsc_dr2.object where '
          +f'mjd between {d.mjd.min()-.012:.7f} and {d.mjd.max()+.012:.7f} and deltamjd<.36 and ndet<24 and '
           'least(gmag,rmag,imag,zmag,vrmag) between 20.75 and 24.15 and ('+' or '.join(terms)+') limit 50000')
        print('request',night,len(d),flush=True)
        raw=nsc(sql,timeout=200)
        if not raw.startswith(b'id,ra,dec') or raw.count(b'\n')>=50000:raise ValueError(raw[:100])
        write(dest,raw)
        print('entries',night,raw.count(b'\n')-1,flush=True)
        time.sleep(89)
if __name__=='__main__':
    e,s=windows()
    collect(e)
