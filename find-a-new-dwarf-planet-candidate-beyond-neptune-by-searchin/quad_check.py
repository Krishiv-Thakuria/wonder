"""Replay all short-epoch pointings, then test the links against individual visits."""
from quad_object import reduce,patches,getobj,visit,Catalog,norm,vec,AS,pd,np,fit
from pathlib import Path
import argparse
here=Path('measurements')
def run(freeze=False):
    p=here/'short2013.csv.gz'
    fields=list(patches())
    if freeze:
        d=pd.concat([getobj(i).assign(tile=i) for i in range(len(fields))],ignore_index=True)
        d.to_csv(p,index=False,compression={'method':'gzip','mtime':0})
    d=pd.read_csv(p)
    assert d.tile.nunique()==len(fields)
    c=Catalog()
    cases={}
    counts=[]
    for i,chunk in d.groupby('tile'):
        z=reduce(chunk)
        n,h,f,o=visit(z,fields[i][:2],c,minimum=4)
        counts.append([len(z),*n[:4],h,len(f)])
        for obj,obs in zip(f,o):
            cases[tuple(sorted(obs.id))]=(obj,obs)
    print('raw / unique raw',len(d),d.id.nunique(),'counts with overlap',np.sum(counts,axis=0))
    print('unique retained',len(reduce(d)),'distinct cases',len(cases))
    assert len(cases)==1
    obj,z=next(iter(cases.values()))
    q=pd.read_csv(here/'ND497-cones.csv')
    q=q[q.mid.between(56398.,56402.)].copy()
    q['mjd']=q.mid
    q['V']=q.mag_auto+.31
    q=q.sort_values('mjd').reset_index(drop=True)
    n,h,orbits,obs=visit(q,(315.04,-17.85),c)
    print('measurement only',len(q),n,h,len(orbits))
    assert len(orbits)==1
    b=obs[0]
    ref=pd.read_csv(here/'ND497-matches.csv')
    ref=ref[ref.mid.between(56398.,56402.)]
    assert set(b.measid)==set(ref.measid) and set(b.objectid)==set(z.id)
    assert (b.groupby('objectid').size()==z.set_index('id').ndet.sort_index()).all()
    print('matched exposure counts',z.ndet.tolist(),'n',len(b),'median r',b.mag_auto.median())
    gaps=[]
    for night,x in b.groupby(b.mjd.astype(int)):
        # Refit to other dates only. Keep a fixed starting range across all folds.
        u=z[z.mjd.astype(int)!=night]
        f=fit(u,45.)
        pos=f.predict(x.mjd.values,'W84')[0]
        delta=AS*norm(vec(*pos.T)-vec(x.ra,x.dec))
        print('predicted',night,len(x),delta.round(4).tolist())
        gaps.extend(delta)
    print('omitted date median / maximum arcsec',np.median(gaps),max(gaps))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    run(p.parse_args().freeze)
