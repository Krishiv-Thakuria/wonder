"""Compare Gaia transit positions against multi-year DR3 sources and offset positions."""
from gaia_transit import *


def get_sky(d):
    a=[]
    for i in range(0,len(d),14):
        z=d.iloc[i:i+14]
        cones=["1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',%.9f,%.9f,0.0032))"%(r.ra,r.dec) for r in z.itertuples()]
        sql="""SELECT g.source_id,g.ra,g.dec,g.pmra,g.pmdec,g.phot_g_mean_mag,g.visibility_periods_used,
               g.astrometric_n_good_obs_al FROM gaiadr3.gaia_source AS g WHERE ("""+' OR '.join(cones)+')'
        before=time.monotonic()
        x=query(sql)
        print(i,'sources',len(x),flush=True)
        if len(x):a.append(x)
        if time.monotonic()-before>.7:time.sleep(14)
    return pd.concat(a,ignore_index=True).drop_duplicates('source_id').reset_index(drop=True)


def nearest(d,x):
    b=x[x.visibility_periods_used>=4].copy()
    t=cKDTree(vec(b.ra,b.dec))
    rows=[]
    for sh in [0,-5,5,-9,9]:
        for r in d.itertuples():
            u=vec(r.ra,r.dec+sh/3600)
            c=b.iloc[t.query_ball_point(u,2.3/AS)]
            if not len(c):continue
            years=(r.mjd-57388.5)/365.25
            ra=c.ra+c.pmra.fillna(0.)*years/3600000/np.cos(np.deg2rad(c.dec))
            dec=c.dec+c.pmdec.fillna(0.)*years/3600000
            s=norm(vec(ra,dec)-u)*AS
            j=np.argmin(s)
            p=c.iloc[j]
            rows.append(dict(row=r.Index,shift=sh,transit_id=r.transit_id,gaia_id=c.source_id.iloc[j],sep=s[j],
                 G=p.phot_g_mean_mag,periods=p.visibility_periods_used,transit_mag=r.mag))
    return pd.DataFrame(rows)


def report(freeze=False):
    x=read(False)
    r=inspect(x)
    r=r[r.miss28<3].copy()
    d=x.iloc[np.unique(r[['i','j']])]
    path=saved/'gaia4-repeat.csv'
    if freeze:nearest(d,get_sky(d)).to_csv(path,index=False)
    a=pd.read_csv(path)
    print('unique',len(d))
    for distance in (.3,.6,1.,1.5):
        q=a[a.sep<distance]
        match=q[q['shift']==0].row
        r['fixed']=r.i.isin(match).astype(int)+r.j.isin(match).astype(int)
        print('radius',distance,q.groupby('shift').size().to_dict(),'per pair',r.fixed.value_counts().to_dict())
        if distance==.6:print(r[r.fixed==0].round(3).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    report(p.parse_args().freeze)
