"""Additional high latitude tests selected without looking at image flux."""
from north_check import *
from plane_chips import find_archive,retrieve
from crowded_confirmation import filters
from decam_measure import measure
import os,subprocess


def plan(a,g):
    ex=all_visits()
    h=ex[(abs(ex.dec+43.1)<2.7)&(abs(ex.ra-7)<3.5)&ex.mjd.between(55801,59349)].copy()
    h['mid']=h.mjd+h.exptime/172800.
    h=h[np.min(abs(h.mid.values[:,None]-a.mjd.values),axis=1)>.55].copy()
    rd,c,_=g.predict(h.mid.values,'W84')
    h['ra0'],h['dec0']=rd.T
    h['sep']=AS*norm(vec(*rd.T)-vec(h.ra,h.dec))/3600
    h['sigma']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    h['margin']=h.depth95+h['filter'].map(filters)-a.V.median()
    h=h[(h.sep<.95)&(h.sigma<.45)&(h.margin>1.)&h['filter'].isin(['r','i','z'])].copy()
    h['score']=h.margin-3.5*h.sigma-h.fwhm-.5*h.sep
    h=h.sort_values('score',ascending=False)
    x=h.groupby(h.mid.astype(int),sort=False).head(1).copy()
    x.to_csv(w/'visits.csv',index=False)
    print('survey',len(h),'nights',len(x),flush=True)
    print(x[['mid','exposure','expnum','filter','sep','sigma','margin','exptime']].head(6).round(4).to_string(index=False))
    return x


def image(r):
    q=find_archive(w,r)
    if q is None:return
    root=Path(os.environ.get('BASE','.'))
    size=int(subprocess.check_output(['du','-sk',str(root)]).split()[0])*1024
    if size>18_480_000_000 or (ROOT/'halt').exists():return
    retrieve(q,timeout=450,folder=w)
    p=w/(q.id+'.target.fits')
    if not p.exists():return
    q.mjd=r.mid
    q.band=r.filter
    q.exposure=r.exptime
    q.sigmax=r.sigma
    result=measure(q,filename=p)
    print('measured',result,flush=True)
    pd.DataFrame([result]).to_csv(w/f'pixel-{int(r.expnum)}.csv',index=False)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--index',type=int)
    arg=p.parse_args()
    x=plan(*load(True))
    if arg.index is not None:image(list(x.itertuples())[arg.index])
