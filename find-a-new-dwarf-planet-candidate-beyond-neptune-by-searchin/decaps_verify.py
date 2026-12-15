"""Examine fitted DECaPS paths on unselected images and individual visit dates."""
from decaps_search import *
from four_mixed import fit,cols,AS,norm,vec,north_independent
from four_pixels import choose
from orbit import Fit
from rubin_legacy import bands
def folder(n,cap):return strip/f'run-{n:02d}-{cap}'
def model(w,k):
    s=pd.read_csv(w/'orbits.csv')
    b=pd.read_csv(w/'positions.csv')
    r=s[s.trial==k].iloc[0]
    d=b[b.id.isin(r.ids.split())].sort_values('mjd')
    f=Fit(d.mjd,'W84',d.ra,d.dec,.21,epoch=r.epoch,limits=(54500.,61800.)).solve(r[cols].values.astype(float))
    assert abs(f.rms-r.rms)<.001
    return d,r,f
def available(d,g,ex):
    b=ex[(abs(ex.dec-d.dec.mean())<4.)&(abs(ex.ra-d.ra.mean())<5.5)].copy()
    b['mid']=b.mjd+b.exptime/172800.
    b['gap']=np.min(abs(b.mid.values[:,None]-d.mjd.to_numpy()),axis=1)
    b=b[b.gap>.46].copy()
    t=b.mid.to_numpy()
    rd,c,_=g.predict(t,'W84')
    b['ra0'],b['dec0']=rd.T
    b['sep']=AS*norm(vec(*rd.T)-vec(b.ra,b.dec))/3600.
    b['sigma']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    b['margin']=b.depth95+b['filter'].map(bands)-d.V.median()
    b=b[(b.sep<1.05)&(b.sigma<2.2)&(b.margin>-.65)].copy()
    b['score']=b.margin-1.2*b.sigma-b.fwhm-.3*b.sep
    return b.sort_values('score',ascending=False)
def run(w,trial=None,image=None):
    s=pd.read_csv(w/'orbits.csv')
    print(s[['trial','r','rms','q','hold','inc','H']].round(3).to_string(index=False),flush=True)
    ex=all_visits()
    for k in ([trial] if trial is not None else s[s.rms<.24].trial):
        d,r,f=model(w,k)
        p=w/f'check-{k}'
        p.mkdir(exist_ok=True)
        a=available(d,f,ex)
        print(k,'rows',len(a),'nights',a.mid.astype(int).nunique(),flush=True)
        print(a[['expnum','mid','filter','gap','sep','sigma','margin','exptime']].round(4).head(5).to_string(index=False),flush=True)
        a.to_csv(p/'plan.csv',index=False)
        if trial is not None and image is not None:
            north_independent.w=p
            north_independent.image(list(a.itertuples())[image])
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=4)
    p.add_argument('--cap',type=int,default=12100)
    p.add_argument('--trial',type=int)
    p.add_argument('--image',type=int)
    a=p.parse_args()
    run(folder(a.n,a.cap),a.trial,a.image)
