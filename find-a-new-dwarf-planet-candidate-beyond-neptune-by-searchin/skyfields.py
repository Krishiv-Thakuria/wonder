"""Survey consecutive-visit SkyMapper fields ranked solely by cadence and depth."""
import argparse
from skymapper import *
from sky import AS,norm,vec
from scipy.spatial import cKDTree

images="SELECT image_id,night_mjd,ra,decl,field_id,exp_time,filter,img_qual,fwhm_mean FROM dr4.images WHERE exp_time>=40 AND img_qual<4 AND filter IN ('g','r','i','z')"
pilots=[(26.4,-1.25,2.),(337.,-11.15,2.),(155.,-11.,2.)]


def rank():
    d=get(images,500000)
    d=d[d.fwhm_mean.between(.7,3.6)].sort_values('image_id')
    p=vec(d.ra,d.decl)
    centers=np.unique(np.round(d[['ra','decl']].values),axis=0)
    xyz=vec(*centers.T)
    pole=vec(270.,66.5607)
    elat=np.degrees(np.arcsin(xyz@pole))
    tree=cKDTree(p)
    scores=[]
    for j,sel in enumerate(tree.query_ball_point(xyz,2.4*3600/AS)):
        if abs(elat[j])>27 or len(sel)<18:continue
        x=d.iloc[sel]
        days=np.unique(x.night_mjd)
        season=np.rint((days-51544.5)/365.25-((centers[j,0]-100.)%360.)/360.).astype(int)
        if len(days)<12 or len(np.unique(season))<3:continue
        hits=np.unique(season,return_counts=True)[1]
        weight=sum(np.minimum(hits,12)**.65)
        score=weight*np.minimum(1.4,np.sqrt(len(days)/25))*(.75+.75*np.exp(-abs(elat[j])/10))
        scores.append((score,j,len(days),len(hits)))
    out=[dict(tile=i,ra=ra,dec=dec,radius=r,score=0.,days=0,seasons=0,beta=0.) for i,(ra,dec,r) in enumerate(pilots)]
    chosen=[vec(a,b) for a,b,_ in pilots]
    for score,j,days,seasons in sorted(scores,reverse=True):
        if min(norm(xyz[j]-np.array(chosen)))*AS<4.95*3600:continue
        chosen.append(xyz[j])
        ra,dec=centers[j]
        out.append(dict(tile=len(out),ra=ra,dec=dec,radius=2.6,score=score,days=days,seasons=seasons,beta=elat[j]))
        if len(out)>=180:break
    a=pd.DataFrame(out)
    a.to_csv(root/'fields.csv',index=False)
    return a


def fields():
    return pd.read_csv(root/'fields.csv') if (root/'fields.csv').exists() else rank()


def filtered(row):
    # Avoid persistent counterparts in four independent reference surveys.
    q=groups(row.ra,row.dec,row.radius)
    if row.tile<3:return q
    q+=' AND ngood>0 AND (g_psf IS NOT NULL OR r_psf IS NOT NULL OR i_psf IS NOT NULL OR z_psf IS NOT NULL)'
    for col in ['gaia_dr3_dist1','ps1_dr1_dist','ls_dr9_dist','nsc_dr2_dist']:
        q+=f' AND ({col} IS NULL OR {col}>0.9)'
    return q


def retrieve(stop,delay,start=0):
    table=fields().head(stop)
    print(len(table),table.head(9).round(3).to_string(index=False),flush=True)
    last=0
    fails=0
    for r in table.iloc[start:].itertuples():
        if (root/'stop').exists() or (DATA/'epoch/halt').exists():return
        if sum(p.stat().st_size for p in root.rglob('*') if p.is_file())>280e6:return
        sql=filtered(r)
        if file(sql).exists():continue
        time.sleep(max(0,last+delay-time.monotonic()))
        if (root/'stop').exists() or (DATA/'epoch/halt').exists():return
        try:
            d=get(sql,200000)
            print('tile',r.tile,len(d),'mjd',d.mean_epoch.min(),d.mean_epoch.max(),flush=True)
            fails=0
        except (ValueError,requests.RequestException) as exc:
            print('failure',r.tile,type(exc).__name__,str(exc)[:130],flush=True)
            if isinstance(exc,requests.HTTPError) and exc.response.status_code in [401,403,429]:break
            fails+=1
            if fails>2:break
        last=time.monotonic()+fails*75


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument("--start",type=int,default=0)
    p.add_argument('--stop',type=int,default=3)
    p.add_argument('--delay',type=float,default=48)
    p.add_argument('--rank',action='store_true')
    a=p.parse_args()
    if a.rank:print(rank().head(12).to_string(index=False))
    else:retrieve(a.stop,max(35.,a.delay),a.start)
