"""Test the two-pointing trajectory in independent DECam observations."""
from four_border import *
from four_pixels import choose,north_independent
from known import intersections

def load():
    r=pd.read_csv(cross/'edge-fit.csv').iloc[0]
    d=pd.read_csv(cross/'edge-visits.csv')
    d=d[d.case==r.case].sort_values('mjd')
    g=fit(d,r)
    return r,d,g
def image(i):
    r,d,g=load()
    a=choose(d,g,'outside')
    w=cross/'outside'
    w.mkdir(exist_ok=True)
    a.to_csv(w/'plan.csv',index=False)
    north_independent.w=w
    north_independent.image(list(a.itertuples())[i])
def check():
    r,d,g=load()
    ex=all_visits()
    tables=[]
    for i in (0,1,2,3,4,5):
        w=ROOT/'outer'/f'{i:03d}.csv.gz'
        if not w.exists():continue
        s=sample(pd.read_csv(w),ex)
        tables.append(s[s.ra.between(49.,58.)])
    b=pd.concat(tables,ignore_index=True).drop_duplicates('id')
    z=b[b.id.isin(d.id)]
    print('members',len(z),flush=True)
    print(z[['id','ndet','start','expnum','filter','err','raerr','decerr','flags','V']].to_string(index=False))
    sig=np.maximum(z.raerr,z.decerr).to_numpy()
    for floor in (.09,.15,.2,.25,.3):
        w=np.hypot(sig,floor)
        h=g.__class__(z.mjd,site,z.ra,z.dec,w,epoch=g.epoch,limits=(55000.,61500.)).solve(g.state)
        print('weighted',floor,h.chi2,chi2.sf(h.chi2,4),elements(h.state)['r'],flush=True)
    x=b[~b.id.isin(d.id)].copy()
    t,ix=np.unique(x.mjd,return_inverse=True)
    rd,c,_=g.predict(t,site)
    x['sep']=AS*norm(vec(x.ra,x.dec)-vec(*rd.T)[ix])
    print('nearest extra',x.nsmallest(5,'sep')[['id','mjd','V','sep']].round(3))
    print('archive',intersections(g.state,g.epoch).head(8),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--image',type=int)
    arg=p.parse_args()
    if arg.image is None:check()
    else:image(arg.image)
