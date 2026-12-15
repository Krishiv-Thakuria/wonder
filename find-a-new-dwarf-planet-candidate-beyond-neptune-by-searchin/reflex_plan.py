"""Identify independent deep visits and test the highest precision mixed fits."""
from reflex_search import *
from rubin_legacy import bands
from ztf_sparse import seasons
import north_independent
def solve(d,r):
    st=d.code.to_numpy()
    sig=np.where(st=='X05',.105,.17)
    return Fit(d.mjd,st,d.ra,d.dec,sig,epoch=r.epoch,limits=(54000.,61700.)).solve(r[cols].to_numpy(float))
def forecast(d,g,ex):
    m=d[d.code=='W84']
    h=ex[(abs(ex.dec-m.dec.mean())<7)&(abs(ex.ra-m.ra.mean())<10)].copy()
    h['mid']=h.mjd+h.exptime/172800.
    h['gap']=np.min(abs(h.mid.to_numpy()[:,None]-d.mjd.to_numpy()),axis=1)
    h=h[h.gap>.55].copy()
    rd,c,_=g.predict(h.mid.to_numpy(),'W84')
    h['ra0'],h['dec0']=rd.T
    h['sep']=AS*norm(vec(*rd.T)-vec(h.ra,h.dec))/3600.
    h['sigma']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    h['margin']=h.depth95+h['filter'].map(bands)-d.V.median()
    h=h[(h.sep<1.07)&(h.sigma<3)&(h.margin>-.75)].copy()
    h['score']=h.margin-h.sigma*1.9-h.fwhm*.72-h.sep*.4
    return h.sort_values('score',ascending=False)
def products(k,ex):
    w=dest/f'{k:02d}'
    v=pd.read_csv(w/'fits.csv')
    b=pd.read_csv(w/'positions.csv')
    a=v[(v.rms<.18)&(v.H<5.8)&(v.q>17)].sort_values('rms')
    cat=Catalog(latest)
    plans=[]
    stats=[]
    for i,r in a.iterrows():
        if (ROOT/'halt').exists() or (dest/'stop').exists():return
        d=b[b.trial==r.trial].sort_values('mjd')
        g=solve(d,r)
        assert abs(g.rms-r.rms)<.0001
        m=d.iloc[0]
        name,prior=cat.near(m.mjd,m.code,m.ra,m.dec,1)[0]
        h=forecast(d,g,ex)
        plans.append(h.assign(trial=r.trial))
        deep=h[(h.sep<.96)&(h.gap>4)&(h.sigma<.48)&(h.margin>.65)]
        q=deep.iloc[0] if len(deep) else None
        stats.append(dict(trial=r.trial,seasons=seasons(d.mjd,d.ra.mean()).nunique(),rms=r.rms,H=r.H,r=r.r,q=r.q,inc=r.inc,
                nearest=name,prior=prior,dV=np.ptp(d.V),nights=deep.mid.astype(int).nunique(),
                best=q.expnum if len(deep) else 0))
        print('plan',k,r.trial,'rms H q dV prior',np.round([r.rms,r.H,r.q,np.ptp(d.V),prior],3),'nights',stats[-1]['nights'],'best',stats[-1]['best'],flush=True)
    if plans:
        pd.concat(plans,ignore_index=True).to_csv(w/'plan.csv',index=False)
        pd.DataFrame(stats).to_csv(w/'screen.csv',index=False)
    (w/'planned').write_text(str(len(stats)))
def pixel(k,j,num):
    w=dest/f'{k:02d}'
    a=pd.read_csv(w/'plan.csv')
    r=next(a[(a.trial==j)&(a.expnum==num)].itertuples())
    target=w/f'image-{j}'
    target.mkdir(exist_ok=True)
    north_independent.w=target
    print('test',j,num,r.ra0,r.dec0,r.margin,r.sigma,flush=True)
    north_independent.image(r)
def run(minutes):
    end=time.monotonic()+60.*minutes
    ex=all_visits()
    while True:
        for p in sorted(dest.glob('??/stats.json')):
            if (ROOT/'halt').exists() or (dest/'stop').exists():return
            if not (p.parent/'fits.csv').exists() or (p.parent/'planned').exists():continue
            products(int(p.parent.name),ex)
        if time.monotonic()>=end:break
        time.sleep(70)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--image',type=int,nargs=3)
    p.add_argument('--minutes',type=int,default=0)
    a=p.parse_args()
    if a.image:pixel(*a.image)
    else:run(a.minutes)
