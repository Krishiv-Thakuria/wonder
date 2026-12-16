"""Register K2 channel 31 against Gaia DR3 bright, relatively isolated stars."""
from k2_na6test import *
from scipy.spatial import cKDTree
from scipy.ndimage import gaussian_filter,map_coordinates
gaia=base/'astrometry'
def sources():
    gaia.mkdir(exist_ok=True)
    path=gaia/'bright.csv'
    if not path.exists():
        sql="""SELECT TOP 40000 source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,bp_rp,ruwe
            FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),
            CIRCLE('ICRS',269.805,-28.694,0.312)) AND phot_g_mean_mag<16.5"""
        if stop():raise SystemExit
        r=requests.get('https://gea.esac.esa.int/tap-server/tap/sync',
            params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql),timeout=(45,186))
        r.raise_for_status()
        if not r.content.startswith(b'source_id,'):raise ValueError(r.content[:100])
        path.write_bytes(r.content)
    a=pd.read_csv(path)
    print('stars',len(a),hashlib.sha256(path.read_bytes()).hexdigest(),flush=True)
    assert 150<len(a)<40000
    return a
def screen(a):
    u=vec(a.ra,a.dec)
    d=cKDTree(u).query(u,k=2)[0][:,1]*AS
    z=a[(d>12.)&a.phot_g_mean_mag.between(12.2,15.5)&(a.ruwe.fillna(2.)<1.5)].copy()
    print('isolated',len(z))
    return z
if __name__=='__main__' and '--download' in sys.argv:screen(sources())

def locations(a,t):
    years=(t-57388.5)/365.25
    ra=a.ra+a.pmra.fillna(0.)*years/3.6e6/np.cos(np.deg2rad(a.dec))
    dec=a.dec+a.pmdec.fillna(0.)*years/3.6e6
    return np.c_[ra,dec]

def center(img,xy):
    # Iterated Gaussian-weighted centroids after removing a local pedestal.
    x,y=np.mgrid[-4:5,-4:5].reshape(2,-1)
    raw=np.rint(xy).astype(int)
    u=raw[:,0,None]+x;v=raw[:,1,None]+y
    stamps=img[v,u].astype(float)
    limit=np.sum(np.isfinite(stamps),axis=1)>=75
    ring=x*x+y*y>=12
    sky=np.nanmedian(stamps[:,ring],axis=1)
    flux=np.nan_to_num(stamps-sky[:,None])
    peak=flux.max(axis=1)
    keep=limit&(peak>400)&(peak<21500)
    p,q=xy.T
    for _ in range(9):
        d=(u-p[:,None])**2+(v-q[:,None])**2
        w=np.exp(-.5*d/.92**2)*flux.clip(min=0.)
        s=w.sum(axis=1)
        p=(w*u).sum(axis=1)/np.maximum(s,.01)
        q=(w*v).sum(axis=1)/np.maximum(s,.01)
    off=np.c_[p,q]-xy
    return off,keep&(norm(off)<1.35)

def check_sample(label,a,step):
    rows=[]
    d=pd.read_csv(lead/(label+'.csv')).sort_values('tdb')
    where=root if label in 'ABCD' else early if label in 'EF' else previous
    for j,k in enumerate(d['index'].to_list()[::step]):
        if stop():raise SystemExit
        im,h,t=load(where/f'{k}.npz')
        w=wcs(h)
        xy=w.all_world2pix(locations(a,t),0,quiet=True)
        keep=((xy>10)&(xy<[im.shape[1]-11,im.shape[0]-11])).all(axis=1)
        off,good=center(im,xy[keep])
        star=a.loc[keep].reset_index(drop=True)
        z=star[['source_id','phot_g_mean_mag','bp_rp']].copy()
        z['x'],z['y']=xy[keep].T
        z['dx'],z['dy']=off.T
        z['group']=label;z['frame']=k;z['tdb']=t
        rows.append(z[good])
        print(label,k,int(good.sum()),np.median(off[good],axis=0).round(4),flush=True)
    return pd.concat(rows,ignore_index=True)

def report(z):
    for label,g in z.groupby('group'):
        h=g.groupby('frame')[['dx','dy']].median()
        v=g.groupby('source_id')[['dx','dy']].median()
        print(label,'frames',len(h),'stars',len(v),'shift',v.median().round(4).tolist(),
              'frame rms',h.std().round(4).tolist(),flush=True)
def calibrate(groups,step):
    a=screen(sources())
    z=pd.concat([check_sample(group,a,step) for group in groups],ignore_index=True)
    z.to_csv(gaia/f'centers-{groups}.csv.gz',index=False)
    report(z)
if __name__=='__main__' and '--download' not in sys.argv:
    calibrate(sys.argv[1],int(sys.argv[2]))
