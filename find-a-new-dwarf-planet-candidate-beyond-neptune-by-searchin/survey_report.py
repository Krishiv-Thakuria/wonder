"""Collect search counts, overlapping seeds and extra-sighting residuals."""
import argparse,json
import numpy as np,pandas as pd
from survey_api import ROOT
from fink_orbits import project
from sky import vec,AS,norm,observer
from known import Catalog
from survey_expected import exact


def summarize(mode,limit=305):
    stats=[]
    out=[]
    cat=Catalog()
    for path in sorted((ROOT/mode).glob('*.json')):
        meta=json.loads(path.read_text())
        tile=meta['tile']
        if tile>=limit:continue
        stats.append(meta)
        if not meta['passed']:continue
        b=ROOT/(mode+'-bound')/(path.stem+'.csv')
        f=ROOT/(mode+'-fits')/(path.stem+'.csv')
        if not b.exists() or not f.exists() or min(b.stat().st_size,f.stat().st_size)<10:continue
        fit=pd.read_csv(f)
        bound=pd.read_csv(b,dtype={'extras':str})
        if not len(bound) or not len(fit):continue
        seeds=pd.read_csv(path.with_suffix('.csv.gz'))
        sources=pd.read_csv(ROOT/mode/(path.stem+'.sources.csv.bz2'))
        for row in bound.itertuples():
            q=seeds.iloc[row.seed]
            test=fit[fit.seed==row.seed]
            if not len(test):continue
            a=test.iloc[0]
            ids=list(q[['i','j','k','l']].astype(int))
            more=[] if pd.isna(row.extras) else [int(s) for s in row.extras.split(',')]
            x=sources.iloc[ids+more].sort_values('mjd')
            extra_max=np.nan
            if len(more):
                s=np.array([row.x,row.y,row.z,row.vx,row.vy,row.vz])
                u=sources.iloc[more]
                v=project(s,row.epoch,u.mjd.values,observer(u.mjd.values,'W84'))
                extra_max=np.max(norm(v-vec(u.ra,u.dec))*AS)
            m=np.where(cat.name==a.near)[0]
            residual=np.nan
            if len(m)==1 and a.catalog_max<3:
                positions,_=exact(cat,m[0],x.mjd.values)
                residual=np.max(AS*norm(vec(*positions.T)-vec(x.ra,x.dec)))
            out.append(dict(tile=tile,seed=row.seed,span=q.span,ids=' '.join(x.id),R=row.r,
                            H=row.H,lo=row.lo,hi=row.hi,rms=row.rms,free=a.rms,e=a.e,
                            extra=len(more),extra_max=extra_max,nearest=a.near,
                            matched=a.catalog_max<1,catmax=a.catalog_max,allmax=residual))
    if not stats:return
    w=pd.DataFrame(stats)
    print(mode,'processed',len(w),'fields')
    print('sums including any overlaps',w[['raw','kept','endpoints','admitted','triples','quads','passed']].sum().to_dict())
    if out:
        v=pd.DataFrame(out)
        v.to_csv(ROOT/(mode+'-summary.csv'),index=False)
        print('bound',len(v),'matched',int(v.matched.sum()),'distinct sets',v.ids.nunique(),
              'different known bodies',v[v.matched].nearest.nunique())
        print(v[['tile','seed','R','H','rms','extra','extra_max','nearest','catmax','allmax']].round(3).head(18).to_string(index=False))


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--stop',type=int,default=305)
    cli.add_argument('--sub',nargs='+',default=['pairs','paired'])
    args=cli.parse_args()
    for mode in args.sub:summarize(mode,args.stop)
