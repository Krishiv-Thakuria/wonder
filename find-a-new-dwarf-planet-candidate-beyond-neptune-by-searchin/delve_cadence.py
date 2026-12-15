"""Find recent repeated DECam footprints that have four or more seasons in all."""
from delve_recent import *
from north_fields import all_visits
from ztf_sparse import seasons
from astropy.coordinates import SkyCoord
def rank():
    r=pd.concat([pd.read_csv(p) for p in sorted(root.glob('??.csv.gz'))],ignore_index=True)
    r=r.drop_duplicates('dateobs_center')
    r=r.rename(columns={'ra_center':'ra','dec_center':'dec'})
    r['mjd']=Time(r.dateobs_center.str.rstrip('Z').tolist(),format='isot',scale='utc').mjd
    r['elat']=lonlat(vec(r.ra,r.dec)@EQ2ECL.T)[1]
    r['glat']=SkyCoord(r.ra,r.dec,unit='deg').galactic.b.deg
    z=r[(abs(r.elat)<37)&(r.mjd<=59477.)].sort_values('mjd').reset_index(drop=True)
    older=all_visits()
    old=older[(older.mjd<58665.)&(older.depth95>21.95)&(older.fwhm<1.9)].copy()
    print('recent',len(r),'in range',len(z),'earlier visits',len(old),flush=True)
    x=vec(z.ra,z.dec)
    centers=z.groupby([np.rint(z.ra*2),np.rint(z.dec*2)]).size()
    centers=centers[centers>=2]
    coords=np.asarray(list(centers.index))/2.
    q=vec(*coords.T)
    a=cKDTree(x).query_ball_point(q,.81*3600/AS)
    b=cKDTree(vec(old.ra,old.dec)).query_ball_point(q,.89*3600/AS)
    rows=[]
    for j,ids in enumerate(a):
        if len(ids)<4:continue
        u=z.iloc[ids]
        days=np.unique(u.mjd.astype(int))
        if len(days)<3:continue
        ra,dec=coords[j]
        before=np.unique(old.mjd.iloc[b[j]].astype(int))
        all_days=np.unique(np.r_[days,before])
        ys=seasons(all_days,ra)
        if len(all_days)<8 or len(np.unique(ys))<3:continue
        # Prefer two temporally separated visits per season, with at least
        # three recent nights and some overlap with earlier observations.
        count=np.array([sum(ys==yr) for yr in np.unique(ys)])
        e=abs(u.elat.median())
        gal=abs(u.glat.median())
        rate=len(days)+1.7*sum(count>=2)+np.sum(np.minimum(count,5))*.45
        value=rate*(.55+np.exp(-e/14))*(.77+.23*np.tanh(gal/8))
        rows.append(dict(j=j,ra=ra,dec=dec,radius=.63 if gal>8 else .44,gal=gal,elat=e,score=value,early=len(before),latest=len(days),years=len(count),proposal=u.proposal.mode()[0]))
    picked=[]
    for rec in sorted(rows,key=lambda y:-y['score']):
        if any(AS*norm(q[rec['j']]-q[v['j']])<1.24*3600 for v in picked):continue
        picked.append(rec)
        if len(picked)>=120:break
    d=pd.DataFrame(picked)
    print('choices',len(d))
    print(d.head(8).round(3).to_string(index=False))
    return d
if __name__=='__main__':
    d=rank()
    if len(d):d.to_csv(root/'targets.csv',index=False)
