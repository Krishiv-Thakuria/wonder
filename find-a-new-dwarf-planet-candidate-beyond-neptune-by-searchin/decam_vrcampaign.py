"""Search repeated VR pointings without relying on a catalog proper motion."""
from decam_angulargraph import all_visits
from survey_api import ROOT,nsc,write
from sky import vec,norm,unit,AS
from scipy.spatial import cKDTree
import pandas as pd,numpy as np
import time,requests,sys
root=ROOT/'vr-campaign'
def stop():return (ROOT/'halt').exists() or (root/'stop').exists()
def centers():
    root.mkdir(exist_ok=True)
    ex=all_visits()
    data=[]
    for left,right in [(56767,56779),(57125,57135),(57160,57168)]:
        z=ex[(ex['filter']=='VR')&ex.exptime.between(25,76)&ex.mjd.between(left,right)&
             (ex.depth95>21.4)&(abs(ex.elat)<25)].sort_values('mjd').reset_index(drop=True)
        pos=vec(z.ra,z.dec)
        tree=cKDTree(pos)
        nights=(z.mjd-.6).astype(int).to_numpy()
        used=[]
        for i in np.unique(np.round(pos*190).astype(int),axis=0,return_index=True)[1]:
            ids=tree.query_ball_point(pos[i],.83*3600/AS)
            n,c=np.unique(nights[ids],return_counts=True)
            count=sum(c>=3)
            if count<3:continue
            r=z.iloc[i]
            score=(count+.1*np.log1p(len(ids)))*np.exp(-.021*abs(r.elat))*(np.median(z.iloc[ids].depth95)-20.)
            used.append((score,i,count))
        chosen=[]
        for score,i,n in sorted(used,reverse=True):
            if len(chosen) and min(norm(pos[chosen]-pos[i]))*AS<2.32*3600:continue
            r=z.iloc[i]
            chosen.append(i)
            data.append(dict(ra=r.ra,dec=r.dec,lo=left,hi=right,score=score,dates=n,elat=r.elat,glat=r.glat))
    a=pd.DataFrame(data).sort_values('score',ascending=False).reset_index(drop=True)
    a.to_csv(root/'centers.csv',index=False)
    print('tiles',len(a),a.groupby('lo').size().to_dict(),flush=True)
    return a
def query(r,radius=1.76):
    return ('select id,ra,dec,mjd,raerr,decerr,ndet,deltamjd,vrmag,vrerr,fwhm,asemi,bsemi,class_star,flags from nsc_dr2.object where '
            f'q3c_radial_query(ra,dec,{r.ra:.7f},{r.dec:.7f},{radius:.5f}) and mjd between {int(r.lo)} and {int(r.hi)} '
            'and ndet between 2 and 12 and nphot>=2 and deltamjd between .001 and .072 '
            'and flags<=7 and vrmag between 17.0 and 23.95 and vrerr<.36 limit 48000')
def collect(minutes=151):
    a=centers()
    limit=time.monotonic()+minutes*60
    fails=0
    for i,r in a.iterrows():
        if stop() or time.monotonic()>limit:return
        if sum(f.stat().st_size for f in root.glob('*/catalog.csv.gz'))>65e6:return
        d=root/str(i)
        d.mkdir(exist_ok=True)
        f=d/'catalog.csv.gz'
        if f.exists():continue
        try:
            print('fetch',i,r.ra,r.dec,r.dates,flush=True)
            b=nsc(query(r),timeout=189)
            if not b.startswith(b'id,ra,dec') or b.count(b'\n')>=48000:raise ValueError(b[:65])
            write(f,b)
            print('entries',i,len(pd.read_csv(f)),f.stat().st_size,flush=True)
            fails=0
        except (ValueError,requests.RequestException) as e:
            print('skip',i,str(e)[:82],flush=True)
            fails+=1
            if getattr(getattr(e,'response',None),'status_code',0) in [401,403,429] or fails>2:return
        time.sleep(139)
if __name__=='__main__':collect()
