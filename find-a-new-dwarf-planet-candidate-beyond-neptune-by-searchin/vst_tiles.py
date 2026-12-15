"""Rank repeated pointings and locate astrometric controls in VST-ATLAS DR5."""
from vst_archive import *
from sky import vec,norm,AS,tdb,earth,lonlat,EQ2ECL
from known import Catalog
from scipy.spatial import cKDTree


def survey(name='VST-ATLAS'):
    a=inventory(name)
    a=a[(a['filter'].str[0].isin(list('griz')))&(a.t_max-a.t_min<.12)].copy().reset_index(drop=True)
    a['mjd']=(a.t_min+a.t_max)/2
    a['day']=a.mjd.astype(int)
    a['elat']=lonlat(vec(a.s_ra,a.s_dec)@EQ2ECL.T)[1]
    return a


def centers(a):
    v=vec(a.s_ra,a.s_dec)
    nearby=cKDTree(v).query_ball_tree(cKDTree(v),.19*3600./AS)
    days=a.day.to_numpy()
    result=[]
    for i,j in enumerate(nearby):
        if i!=min(j):continue
        n=np.unique(days[j])
        t=a.iloc[i]
        result.append(dict(i=i,ra=t.s_ra,dec=t.s_dec,elat=t.elat,n=len(j),nights=len(n),span=np.ptp(n),
            years=len(np.unique(np.floor((n-51544.-t.s_ra/360.*365.25)/365.25))),indices=' '.join(map(str,j))))
    return pd.DataFrame(result).sort_values(['nights','years','span'],ascending=False)


def calibrators(a):
    # Approximate positions on integral days for selection, not photometry.
    cat=Catalog()
    offsets=[]
    t=a.day.to_numpy()+.25
    u=vec(a.s_ra,a.s_dec)
    for day,idx in a.groupby('day').indices.items():
        epoch=float(tdb(day+.25))
        sky=cat.approx(epoch,earth(np.array([epoch]))[0])
        ids,stars=cKDTree(u[idx]),cKDTree(sky)
        for j,targets in enumerate(ids.query_ball_tree(stars,.49*3600/AS)):
            for k in targets:
                i=idx[j]
                offsets.append(dict(i=i,name=cat.name[k],sep=AS*norm(u[i]-sky[k])/3600))
    return pd.DataFrame(offsets).join(a,on='i')


if __name__=='__main__':
    a=survey()
    print('rows',len(a),flush=True)
    x=centers(a)
    x.to_csv(base/'atlas-groups.csv',index=False)
    print(x.head(8).round(2).to_string(index=False),flush=True)
    d=calibrators(a)
    d.to_csv(base/'atlas-known.csv',index=False)
    s=d.groupby('name').day.nunique()
    print('control nights',s.nlargest(10),flush=True)
    print(d[d.name.str.contains('Sedna|Eris|Orcus|Quaoar|Gonggong|Salacia|Varuna|Ixion|Makemake|2007 OR10|Haumea|2002 MS4')][['i','name','mjd','sep','filter','abmaglim']].round(3).head(32).to_string(index=False))
