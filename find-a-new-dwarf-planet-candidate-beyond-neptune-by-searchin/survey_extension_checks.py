"""Time and position duplication, motion and translated paths for NSC extensions."""
import argparse
from functools import lru_cache
from scipy.spatial import cKDTree
import numpy as np, pandas as pd
from sky import rows, AS, vec, basis, norm
from survey_extend import dest, archive, Catalog, state, solve, alltruth, ROOT
from survey_fields import exposures


@lru_cache(maxsize=3)
def records(tile):
    q=pd.read_csv(ROOT/'fields'/f'{tile:04d}.csv.gz')
    return q,cKDTree(vec(q.ra,q.dec))


def offsets():
    # Equally spaced golden-angle control tracks, uniform area from 3 to 60 arcsec.
    i=np.arange(16384)
    theta=np.pi*(3-np.sqrt(5))*i
    radius=np.sqrt(9+(3600-9)*(i+.5)/len(i))
    return np.vstack([[0.,0.],np.column_stack([np.cos(theta),np.sin(theta)])*radius[:,None]])


def verify(name,sky,meta,cat,w84):
    file=dest/(name.replace(' ','_')+'-positions.csv')
    d=pd.read_csv(file)
    a=archive(name)
    j=np.flatnonzero(cat.name==name).item()
    prior=solve(a,state(cat,j),cat.t[j])
    p=sky[(sky.name==name)&sky.tile.isin(d.tile.unique())]
    p=p[(p.mid<a['mjd'].min()-90)|(p.mid>a['mjd'].max()+90)].copy()
    # Keep the same visits for every translation, away from cone edges.
    from survey_download import fields
    sizes={tile:v[2] for tile,v in fields()}
    p=p[p.off+62./3600<p.tile.map(sizes)].drop_duplicates('expnum').sort_values('mid')
    shift=offsets()
    count=np.zeros(len(shift),dtype='i4')
    nights=np.zeros_like(count)
    pred=prior.predict(p.mid.values,'W84')[0]
    last=-1
    for v,r in zip(pred,p.itertuples()):
        if r.day!=last:
            last=r.day
            seen=np.zeros(len(shift),bool)
        raw,tree=records(r.tile)
        uv=vec(*v)
        ids=np.array(tree.query_ball_point(uv,62/AS),int)
        ids=ids[abs(raw.mjd.values[ids]-meta.at[r.expnum,'mjd'])<.000005]
        if not len(ids):continue
        s=raw.iloc[ids]
        xy=(vec(s.ra,s.dec)-uv)@basis(uv)[:2].T*AS
        hit=cKDTree(xy).query(shift,distance_upper_bound=.4)[0]<.4
        count+=hit
        nights+=hit&(~seen)
        seen|=hit
    uv=vec(*prior.predict(d.mid.values,'W84')[0].T)
    meas=vec(d.ra,d.dec)
    delta=np.einsum('nij,nj->ni',basis(uv)[:,:2],meas-uv)*AS
    d['east'],d['north']=delta.T
    d['seeing']=d.expnum.map(meta.fwhm)
    d['image']=d.expnum.map(meta.exposure)
    d['itf']=np.nan
    if w84 is not None:
        for k,r in d.iterrows():
            a=w84[abs(w84['mjd']-r.mid)<2/86400]
            sep=norm(vec(a['ra'],a['dec'])-meas[k])*AS
            d.loc[k,'itf']=sum(sep<1.25)
    # This is a local coincidence diagnostic, conditional on finding a match.
    score=(count[1:]>=count[0])&(nights[1:]>=nights[0])
    print(name,'visits',len(p),'hits',count[0],'nights',nights[0],
          'max translated',max(count[1:]),'at least as many',sum(score),'of',len(score),
          'motion',round(norm(meas[-1]-meas[0])*AS,3),
          'expected',round(norm(uv[-1]-uv[0])*AS,3),
          'itf',None if w84 is None else int(d.itf.sum()),flush=True)
    return d[['name','tile','id','expnum','image','mid','ra','dec','raerr','decerr','mag','err',
             'filter','flags','fwhm','seeing','east','north','before','residual','held','itf']]


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--name',action='append')
    parser.add_argument('--itf',action='store_true')
    arg=parser.parse_args()
    w=None
    if arg.itf:
        allobs=rows()
        w=allobs[allobs['code']==b'W84']
    meta=exposures().drop_duplicates('expnum').set_index('expnum')
    sky=alltruth()
    cat=Catalog()
    names=arg.name or sorted(pd.read_csv(dest/'summary.csv').name)
    pd.concat([verify(n,sky,meta,cat,w) for n in names]).to_csv(
        dest/'checked.csv',index=False,float_format='%.9f')
