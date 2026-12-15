"""Check the low-speed edge of the SDSS moving-source sample against isolated tracklets."""
from movers_sdss import *
from sky import rows,vec,norm,AS,basis,observer,unit,tdb
from scipy.spatial import cKDTree


def data(tag):
    x=pd.read_csv(folder/(tag+'.csv.gz'),dtype={'objID':str})
    x['mjd']=Time(x.TAIr.values,format='mjd',scale='tai').utc.mjd
    x['ra'],x['dec']=x.RAJ2000,x.DEJ2000
    x['V']=x.rmag+.32
    x['id']='S'+x.objID
    x['timevar']=x.e_rowV+x.e_colV
    xy=vec(x.ra,x.dec)
    b=basis(xy)[:,:2]
    dv=observer(x.mjd.values+.005,'645',True)-observer(x.mjd.values-.005,'645',True)
    ref=-np.einsum('ijk,ik->ij',b,dv)*AS/.24
    x['rx'],x['ry']=ref.T
    x['delta40']=norm(x[['rowV','colV']].values-ref/40.)
    x['sigma40']=x.delta40/np.maximum(1.,x.e_Vel)
    return x


def compare(x):
    a=rows()
    ii=np.flatnonzero(a['code']==b'645')
    obs=a[ii]
    print('MPC 645',len(obs))
    u=vec(obs['ra'],obs['dec'])
    v=vec(x.ra,x.dec)
    g=cKDTree(u)
    z=g.query_ball_point(v,1.5/AS)
    x['archive']=''
    x['archive_id']=-1
    x['delta']=np.nan
    x['sep']=np.nan
    for j,b in enumerate(z):
        if not b:continue
        delta=86400*(obs['mjd'][b]-x.mjd.iloc[j])
        if np.min(abs(delta))>400:continue
        k=b[np.argmin(abs(delta))]
        x.loc[j,'archive']=obs['name'][k].decode().strip()
        x.loc[j,'archive_id']=ii[k]
        x.loc[j,'delta']=delta[np.argmin(abs(delta))]
        x.loc[j,'sep']=AS*norm(u[k]-v[j])
    return x


def audit():
    for tag in ['slow','known']:
        d=data(tag)
        x=compare(d)
        print(tag,len(x),'matches',sum(x.archive!=''),'time',x.delta.quantile([.1,.5,.9]).round(3).values,'offset',x.sep.median())
        print(x.groupby(x.archive=='').agg({'Vel':['median','min'],'V':'median','delta40':'median','R2':'median','sigma40':'median'}).round(3))
        print('unmatched',sum((x.archive=='')&(x.sigma40<2.)&(x.V<22.7)),flush=True)
        x.to_csv(folder/(tag+'-checked.csv.gz'),index=False)


if __name__=='__main__':audit()
