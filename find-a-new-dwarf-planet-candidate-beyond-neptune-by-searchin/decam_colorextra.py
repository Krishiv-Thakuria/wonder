"""Follow a four-season provisional orbit in the measurement catalog without requiring a color group."""
from decam_colortest import *
def forecast(w,trial,ex):
    y=pd.read_csv(w/'four.csv').iloc[trial]
    a=timed(pd.read_csv(w/'measure.csv.gz'),ex)
    x=a[a.objectid.isin(y.ids.split())]
    g=Fit(x.mjd,'W84',x.ra,x.dec,x.sig,epoch=y.epoch,limits=(55300.,59200.)).solve(y[cols].to_numpy(float))
    p=ex[(AS*norm(vec(ex.ra,ex.dec)-vec(x.ra.mean(),x.dec.mean()))<3600*12)&~ex.mjd.astype(int).isin(x.mjd.astype(int))].copy()
    p['mid']=p.mjd+p.exptime/172800.
    p['night']=p.mid.astype(int)
    rd,cov,_=g.predict(p.mid.to_numpy(),'W84')
    p['pra'],p['pdec']=rd.T
    p['sig']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
    p['sep']=AS*norm(vec(*rd.T)-vec(p.ra,p.dec))/3600
    p['limitV']=p.depth95+p['filter'].str.lower().map(colors)
    p=p[(p.sep<.94)&(p.sig<2.5)&(p.limitV>22.5)].copy()
    p['score']=p.limitV-p.sep*.43-p.sig*.65-p.fwhm*.25
    p=p.sort_values(['score','expnum'],ascending=False)
    return p
def query(x):
    tests=[]
    for r in x.itertuples():
        d=(5+4*r.sig)/3600.
        tests.append(f'(q3c_radial_query(ra,dec,{r.pra:.8f},{r.pdec:.8f},{d:.8f}) and mjd between {r.mjd-.00005:.7f} and {r.mjd+.00005:.7f})')
    cols='mjd,ra,dec,raerr,decerr,mag_auto,magerr_auto,fwhm,flags,measid,objectid,exposure,filter'
    return f'select {cols} from nsc_dr2.meas where '+' or '.join(tests)+' limit 3000'
def check(d,p):
    b=d.merge(p[['exposure','expnum','pra','pdec','mid','sig','limitV','sep']],on='exposure')
    b['miss']=AS*norm(vec(b.ra,b.dec)-vec(b.pra,b.pdec))
    b['V']=b.mag_auto+b['filter'].str.lower().map(colors)
    b['scaled']=b.miss/np.hypot(b.sig,.2)
    return b.sort_values('scaled')
def fetch(i,j,maximum):
    w=work/f'{i:03d}'
    folder=w/f'extra-{j}'
    folder.mkdir(exist_ok=True)
    p=forecast(w,j,all_visits())
    x=p.drop_duplicates('night').head(maximum)
    print('possible',len(p),'dates',p.night.nunique(),'selected',len(x),flush=True)
    if not len(x):return
    x.to_csv(folder/'plan.csv',index=False)
    for k in range(0,len(x),12):
        if (ROOT/'halt').exists() or (work/'stop').exists():return
        t=x.iloc[k:k+12]
        f=folder/f'meas-{k}.csv.gz'
        live=not f.exists()
        if live:
            b=nsc(query(t),timeout=185)
            if not b.startswith(b'mjd,ra,dec') or b.count(b'\n')>=3000:raise ValueError(b[:110])
            write(f,b)
        b=check(pd.read_csv(f),t)
        print(k,len(b),'near',sum(b.scaled<4),flush=True)
        if len(b):print(b[['expnum','V','flags','sig','miss','scaled','objectid']].head(4).round(3).to_string(index=False),flush=True)
        if live and k+12<len(x):time.sleep(87)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('field',type=int)
    ap.add_argument('trial',type=int)
    ap.add_argument('--maximum',type=int,default=60)
    a=ap.parse_args()
    fetch(a.field,a.trial,a.maximum)
