"""Replay the exact available DR10 cutout sample used in the search.
The query list is frozen because the availability of cutouts can change.
All images, PSFs, predicted positions and measurement errors are regenerated.
"""
from sky import DATA,AS,vec,norm
from legacy import request,frames,score
from sweep import setup
from sweep_test import test
import numpy as np,pandas as pd
import argparse

# Exposure query anchor and approximate midpoint in UTC, from sweep.py.
queries={
    'gct':{
        510296:(57398.35056783333,[510296]),
        803700:(58468.30672640741,[803700]),
        635580:(57843.13325980556,[635580]),
        511919:(57403.31301794445,[511919, 511918]),
        634011:(57839.11430626852,[634011]),
        803341:(58467.29415013889,[803341]),
    },
    'd54':{
        238913:(56563.06640483333,[238913]),
        242720:(56576.08604283333,[242720]),
        680060:(58018.00686075926,[680060]),
        232803:(56546.24130683333,[232803]),
        677712:(58011.12273840741,[677712]),
        562807:(57611.21738925000,[562814, 562807]),
        661306:(57957.31768840741,[661306]),
        661943:(57959.24929740741,[661942]),
        767352:(58361.13561575926,[767352]),
        660486:(57955.27398389815,[660481]),
        662298:(57960.22341274074,[662298]),
        678337:(58013.14030138888,[678320]),
        758849:(58324.23854096296,[758849]),
    },
}

def replay(label):
    f,used=setup(label)
    out=[]
    for anchor,(t,exposures) in queries[label].items():
        rd,_,_=f.predict(np.array([t]),'W84')
        tag=label+'_'+str(anchor)
        path=request(tag,*rd[0],size=128)
        for raw in frames(path):
            meta=raw[0]
            if meta['expnum'] not in exposures:continue
            when=meta['mjd_obs']+meta['exptime']/172800.
            co,cov,_=f.predict(np.array([when]),'W84')
            if norm(vec(*co[0])-vec(*rd[0]))*AS>=14 or abs(when-t)>=.45:raise ValueError(tag)
            photo=score(raw,co[0])
            if not photo:raise ValueError('unable to measure '+tag)
            out.append(dict(tag=tag,ra=co[0,0],dec=co[0,1],gap=np.min(abs(used-t)),
                            sigma=np.sqrt(np.linalg.eigvalsh(cov[0]).max()),**photo))
    expected=sorted(x for t,ids in queries[label].values() for x in ids)
    if sorted(x['exp'] for x in out)!=expected: raise ValueError('incomplete replay')
    pd.DataFrame(out).to_csv(DATA/('hits-'+label+'.csv'),index=False)
    test(label)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('labels',nargs='+',choices=list(queries))
    for name in p.parse_args().labels: replay(name)
