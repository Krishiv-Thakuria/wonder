"""Check an unlabelled five-night source in the DEEP B1 footprint."""
import argparse,time,hashlib
import numpy as np,pandas as pd
from survey_api import ROOT,write,nsc
from survey_fit import fit,Catalog
from survey_bound import profile
from survey_fields import exposures
from survey_expected import exact
from survey_repeat import around
from sky import norm, vec, AS, elements, observer, tdb, lonlat, unit, rows
from identify import ident
from orbit import Fit

ids='105718_8171 105718_8198 105718_8269 105717_10652 105717_10676'.split()
folder=ROOT/'b1'


def target():
    d=pd.read_csv(ROOT/'wide/0019.sources.csv.bz2')
    x=d[d.id.isin(ids)].sort_values('mjd').reset_index(drop=True)
    assert list(x.id)==ids
    q=profile(x)
    f=Fit(x.mjd.values,'W84',x.ra.values,x.dec.values,.2,epoch=q['epoch'],
          limits=(56000.,62500.)).solve(q['state'])
    print('fit 5',q['lo'],q['r'],q['hi'],q['H'],f.rms,'max',norm(f.res).max(),flush=True)
    return x,f


def audit(d,f,itf=False):
    cat=Catalog()
    a=d.iloc[2]
    v=cat.approx(float(tdb(a.mjd)),observer(np.array([a.mjd]),'W84')[0])
    sep=norm(v-vec(a.ra,a.dec))*AS
    w=[]
    for j in np.argsort(sep)[:15]:
        u,_=exact(cat,j,d.mjd.values)
        delta=norm(vec(*u.T)-vec(d.ra,d.dec))*AS
        w.append((cat.name[j],min(delta),max(delta)))
    print('closest',sorted(w,key=lambda a:a[2])[:3],flush=True)
    d=d.copy()
    d['residual']=norm(f.res)
    if itf:
        obs=rows()
        obs=obs[obs['code']==b'W84']
    for j,r in d.iterrows():
        a=d[d.id!=r.id]
        q=profile(a)
        test=Fit(a.mjd.values,'W84',a.ra.values,a.dec.values,.2,epoch=q['epoch'],
                 limits=(58710.,58765.)).solve(q['state'])
        y,c,_=test.predict(np.array([r.mjd]),'W84')
        delta=norm(vec(*y[0])-vec(r.ra,r.dec))*AS
        d.loc[j,'omitted']=delta
        d.loc[j,'sigma']=np.sqrt(np.linalg.eigvalsh(c[0])[-1])
        if itf:
            a=obs[abs(obs['mjd']-r.mjd)<2/86400.]
            d.loc[j,'itf']=sum(norm(vec(a['ra'],a['dec'])-vec(r.ra,r.dec))*AS<1.25)
    cols=['id','expnum','mjd','ra','dec','mag','err','flags','residual','omitted','sigma']
    if itf:cols+=['itf']
    print(d[cols].round(4).to_string(index=False),flush=True)
    d[cols].to_csv(folder/'track.csv',index=False,float_format='%.9f')


def visits(f,filename='predictions.csv'):
    e=exposures().copy()
    e['mid']=e.mjd+e.exptime/172800.
    e=e[(e.dec.between(-9,0))&e.ra.between(344,359.9)].copy()
    xy,cov,r=f.predict(e.mid.values,'W84')
    e['x'],e['y']=xy.T
    e['sigma']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
    e['off']=norm(vec(*xy.T)-vec(e.ra,e.dec))*AS/3600.
    e=e[e.off<1.12].sort_values('mid')
    e=e.rename(columns={'fwhm':'seeing','depth95':'depth'})
    e.to_csv(folder/filename,index=False)
    print(e.groupby(e.mid.astype(int))['sigma'].agg(['size','median']).round(2).tail(15),flush=True)
    return e


def nearby(g,f,label):
    """Search centroids of groups collapsed into one short-lived NSC object."""
    uv=vec(g.x,g.y)
    c=unit(uv.mean(0))
    a,b=lonlat(c)
    rad=(max(norm(uv-c)*AS)+60)/3600
    assert rad<.2
    sql=f"""select id,ra,dec,mjd,ndet,deltamjd,vrmag,vrerr,asemi,bsemi,fwhm,flags
    from nsc_dr2.object where q3c_radial_query(ra,dec,{a:.7f},{b:.7f},{rad:.7f})
    and mjd between {g.mid.min()-.03:.6f} and {g.mid.max()+.03:.6f} and deltamjd<1"""
    path=folder/(label+'-object.csv.gz')
    if not path.exists():
        data=nsc(' '.join(sql.split()),timeout=200)
        if not data.startswith(b'id,ra,dec,mjd'):raise ValueError('bad reply')
        write(path,data)
        time.sleep(12)
    z=pd.read_csv(path)
    if not len(z):return
    p=f.predict(z.mjd.values+60/86400,'W84')[0]
    z['sep']=norm(vec(*p.T)-vec(z.ra,z.dec))*AS
    z=z[z.sep<2.].sort_values('mjd')
    print(label,'objects',len(z),flush=True)
    print(z.round(5).to_string(index=False)[:1900],flush=True)
    z.to_csv(folder/(label+'-hits.csv'),index=False)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--itf',action='store_true')
    p.add_argument('--jpl',action='store_true')
    p.add_argument('--objects',action='store_true')
    p.add_argument('--meas',action='store_true')
    args=p.parse_args()
    folder.mkdir(exist_ok=True)
    d,f=target()
    audit(d,f,args.itf)
    e=visits(f)
    if args.jpl:
        for r in d.itertuples():
            try:
                w=ident('b1-'+r.id,r.mjd,'W84',r.ra,r.dec,width=.012)
                print(r.id,str(w.get('data_second_pass',w))[:800],flush=True)
            except Exception as err:print(str(err)[:140],flush=True)
            time.sleep(10)
    for first in (58723,58753):
        g=e[e.mid.between(first,first+3)].copy()
        label='b1-'+str(first)
        if args.objects:nearby(g,f,label)
        if args.meas:
            w=around('B1',g,f)
            if len(w):w.to_csv(folder/(label+'-measurements.csv.gz'),index=False)
