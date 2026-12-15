"""Pick new sky areas from a record of multi-season visits independent of detections."""
from north_fields import base,more,all_visits,np,pd,AS,vec,norm,cKDTree
from survey_api import nsc,write,ROOT
from ztf_sparse import seasons
import time,requests,argparse


def rank():
    d=more()
    d=d[d.depth95.between(20.6,26.)&(d.fwhm<1.9)].sort_values('mjd')
    grid=np.unique(np.round(d[['ra','dec']].values*2)/2,axis=0)
    sky=vec(d.ra,d.dec)
    centers=vec(*grid.T)
    tree=cKDTree(sky)
    options=[]
    t=d.mjd.to_numpy()
    for i,ids in enumerate(tree.query_ball_point(centers,.88*3600/AS)):
        if len(ids)<9:continue
        day=np.unique(t[ids].astype(int))
        if len(day)<7 or np.ptp(day)<655:continue
        y,n=np.unique(seasons(day,grid[i,0]),return_counts=True)
        if len(y)<3:continue
        # Rank by nights across seasons, identifiable close pairs, and depth.
        e=d.iloc[ids]
        g,b,depth=e.glat.median(),e.elat.median(),e.depth95.median()
        if abs(g)<8:continue
        pair=(np.diff(day)<=60).sum()
        nights=np.sum(np.minimum(n,7)**.63)
        score=nights*np.clip(depth-19,1.3,4.)*(1+np.minimum(10,pair)/17)/(1+abs(b)/37.)
        options.append((score,i,len(day),len(y),len(ids),g,b,depth,pair))
    picked=[]
    fields=[]
    for score,i,days,years,n,g,b,depth,pair in sorted(options,reverse=True):
        if picked and min(norm(centers[i]-np.array(picked)))*AS<1.54*3600:continue
        picked.append(centers[i])
        fields.append(dict(tile=len(fields),ra=grid[i,0],dec=grid[i,1],radius=.77,
            nights=days,years=years,visits=n,glat=g,elat=b,depth=depth,pairs=pair,score=score))
    return pd.DataFrame(fields)


def fields():
    p=base/'fields.csv'
    if not p.exists():rank().to_csv(p,index=False)
    f=pd.read_csv(p)
    # Use smaller circles in the five extremely dense deep fields.
    f.loc[f.tile.isin([0,1,2,3,5]),"radius"]=.23
    return f


def query(r):
    # Include the short same-day groups suppressed in the original search.
    sql=f"""select id,ra,dec,mjd,raerr,decerr,ndet,deltamjd,
    least(gmag,rmag,imag,zmag,vrmag) as mag,least(gerr,rerr,ierr,zerr,vrerr) as err,
    asemi,bsemi,fwhm,class_star,flags,gmag,rmag,imag,zmag,vrmag
    from nsc_dr2.object where q3c_radial_query(ra,dec,{r.ra:.6f},{r.dec:.6f},{r.radius:.6f})
    and deltamjd between 0 and 0.105 and ndet between 1 and 15 and nphot>=1 and flags<=3
    and least(gmag,rmag,imag,zmag,vrmag) between 16.0 and 24.15
    and least(gerr,rerr,ierr,zerr,vrerr) between 0.001 and 0.20"""
    return ' '.join(sql.split())


def run(start,stop,cap):
    errors=0
    w=fields()
    print(len(w),'tiles')
    print(w.head(10).round(2).to_string(index=False))
    for r in w[(w.tile>=start)&(w.tile<stop)].itertuples():
        if (ROOT/'halt').exists() or (base/'stop').exists():break
        if sum(p.stat().st_size for p in base.rglob('*') if p.is_file())>cap*1e6:break
        target=base/f'{r.tile:03d}.csv.gz'
        if target.exists():continue
        t=time.monotonic()
        try:
            data=nsc(query(r),timeout=370)
            n=data.count(b'\n')-1
            if not data.startswith(b'id,ra,dec,mjd') or not data.endswith(b'\n') or b'ERROR' in data or n in (100000,250000,500000,1000000):
                raise ValueError('incomplete')
            write(target,data)
            print('tile',r.tile,'rows',n,'size',target.stat().st_size,'seconds',round(time.monotonic()-t,1),flush=True)
            errors=0
        except (ValueError,requests.RequestException) as exc:
            errors+=1
            print('failure',r.tile,str(exc)[:100],flush=True)
            if errors>=3 or (isinstance(exc,requests.HTTPError) and exc.response.status_code in (401,403,429)):break
        time.sleep(28+errors*40)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=0)
    p.add_argument('--cap',type=int,default=275)
    a=p.parse_args()
    run(a.start,a.stop,a.cap)
