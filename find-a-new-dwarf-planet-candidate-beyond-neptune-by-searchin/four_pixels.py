"""Plan deep, unseen nights for direct pixel tests of the five-point fits."""
from four_assess import *
from crowded_confirmation import filters
import north_independent

def plan(ref):
    d=pd.read_csv(saved/'y4-inputs.csv')
    d=d[d.ref==ref].sort_values('mjd').reset_index(drop=True)
    z=pd.read_csv(saved/'y4-paths.csv')
    r=z[z.ref==ref].iloc[0]
    g=fit(d,r)
    return choose(d,g,ref)

def choose(d,g,ref):
    ex=all_visits()
    h=ex[(abs(ex.dec-d.dec.mean())<4.)&(abs(ex.ra-d.ra.mean())<4.5)].copy()
    h['mid']=h.mjd+h.exptime/172800.
    h['gap']=np.min(abs(h.mid.values[:,None]-d.mjd.values),axis=1)
    h=h[h.gap>5.].copy()
    rd,c,_=g.predict(h.mid.values,site)
    h['ra0'],h['dec0']=rd.T
    h['sep']=AS*norm(vec(*rd.T)-vec(h.ra,h.dec))/3600.
    h['sigma']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    h['margin']=h.depth95+h['filter'].map(filters)-d.V.max()
    h=h[(h.sep<.93)&(h.sigma<.42)&(h.margin>.8)&h['filter'].isin(['r','i','z','g'])].copy()
    h['score']=h.margin-3.*h.sigma-h.fwhm-.4*h.sep
    candidates=h.sort_values('score',ascending=False)
    picks=candidates.groupby(candidates.mid.astype(int),sort=False).head(1).copy()
    print('usable',ref,len(picks),'nights',flush=True)
    print(picks[['expnum','mid','filter','gap','sep','sigma','margin','exptime']].head(3).round(4).to_string(index=False),flush=True)
    return picks

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('ref')
    p.add_argument('--index',type=int)
    a=p.parse_args()
    w=outer/('pixel-'+a.ref)
    w.mkdir(exist_ok=True,parents=True)
    x=plan(a.ref)
    x.to_csv(w/'plan.csv',index=False)
    if a.index is not None:
        north_independent.w=w
        north_independent.image(list(x.itertuples())[a.index])
