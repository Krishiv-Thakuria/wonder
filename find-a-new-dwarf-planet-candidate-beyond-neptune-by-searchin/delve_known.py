"""Predict the isolated 2014 DECam positions from the rest of 2016 EE367's arc."""
from delve_overlap import *
from rubin_within_prior import original
def check(live=False):
    path=saved/'ee367-mpc.csv'
    if live:original('2016 EE367').to_csv(path,index=False)
    b=pd.read_csv(path)
    d=pd.read_csv(saved/'ee367-positions.csv.gz')
    z=pd.read_csv(saved/'ee367-state.csv').iloc[0]
    later=b[b.mjd>=57000.]
    f=Fit(later.mjd,later.code,later.ra,later.dec,.18,epoch=z.epoch,limits=(56000.,61700.)).solve(z[cols].to_numpy(float))
    t,ix=np.unique(d.mjd,return_inverse=True)
    rd,c,_=f.predict(t,site)
    d['error']=AS*norm(vec(*rd.T)[ix]-vec(d.ra,d.dec))
    d['sigma']=np.sqrt(np.linalg.eigvalsh(c)[:,1])[ix]
    d['dt']=86400.*np.min(abs(d.mjd.to_numpy()[:,None]-b.mjd[b.code==site].to_numpy()),axis=1)
    y=d.nsmallest(5,'error')
    print('prior',len(b),'later',len(later),later.mjd.min(),later.mjd.max(),f.rms)
    print(y[['id','expnum','mjd','error','sigma','dt']].round(4).to_string(index=False))
    meta=saved/'ee367-exposures.csv'
    if live:
        a=all_visits()
        a.loc[a.expnum.isin(y.expnum),['expnum','mjd','exptime','filter','exposure']].to_csv(meta,index=False)
    e=pd.read_csv(meta).rename(columns={'mjd':'start'})
    h=y.merge(e,on=['expnum','filter'],validate='one_to_one')
    assert len(h)==5
    hist=b[b.code==site].reset_index(drop=True)
    gap=86400.*abs(h.start.to_numpy()[:,None]-hist.mjd.to_numpy())
    old=hist.iloc[gap.argmin(axis=1)]
    h['start_delta']=gap.min(axis=1)
    h['position']=AS*norm(vec(h.ra,h.dec)-vec(old.ra,old.dec))
    print(h[['expnum','dt','exptime','start_delta','position']].round(4).to_string(index=False))
    assert max(h.start_delta)<.1 and max(h.position)<.1
    print('matched at start',sum(h.start_delta<.1),'next',d.nsmallest(6,'error').error.max())
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    check(p.parse_args().freeze)
