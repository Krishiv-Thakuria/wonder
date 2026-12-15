"""Verify an apparent association between Subaru ab1034 and three Rubin alerts."""
from daily_test import *
from rubin_patch import region_data
from alerts import get_stamp,fits,time
from types import SimpleNamespace

ids=['R170032916622999572','R170032927115575305','R170046118043320552']


def model():
    m=pd.read_csv(out/'daily-tracks.csv')
    d=pd.read_csv(out/'daily-links.csv')
    a=d.set_index('id').loc[ids].reset_index()
    assert (a.name=='ab1034').all()
    init=a[cols].iloc[0].to_numpy(float)
    epoch=a.epoch.iloc[0]
    b=m[m.name=='ab1034']
    x=pd.concat([a.assign(code='X05'),b],ignore_index=True)
    def solve(p):
        return Fit(p.mjd.values,p.code.values.astype('S3'),p.ra.values,p.dec.values,
                   np.where(p.code=='T09',.105,.15),epoch=epoch,limits=(56000.,63000.)).solve(init)
    g=solve(x)
    g.report()
    for i in range(3):
        try:
            f=solve(x.drop(index=i))
            pred,c,_=f.predict(x.mjd.iloc[i:i+1].values,'X05')
            print(ids[i],'omitted',AS*norm(vec(*pred[0])-vec(x.ra.iloc[i],x.dec.iloc[i])),
                  'sigma',np.sqrt(np.linalg.eigvalsh(c[0])[-1]),'r',elements(f.state)['r'],flush=True)
        except Exception as e:print('fit failed',type(e).__name__)
    return g,x


def more(g,x):
    h=SimpleNamespace(ra=187.585,dec=7.989,mjd=61094.)
    d=region_data(h,.16)
    if not len(d):return
    pred,c,_=g.predict(d.utc.values,'X05')
    d['sep']=AS*norm(vec(*pred.T)-vec(d.ra,d.dec))
    d['sigma']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    d['id']='R'+d.measurement_id.astype(str)
    z=d[~d.id.isin(ids)].sort_values('sep')
    print('positions',len(d),'dates',d.utc.astype(int).nunique(),'others within 1',sum(z.sep<1),flush=True)
    print(z[['id','utc','ra','dec','mag','band','sep','sigma']].round(5).head(6).to_string(index=False),flush=True)
    d.to_csv(folder/'other1034.csv',index=False)


def fetch(ids):
    for k in ids:
        try:
            p=get_stamp(k[1:])
            with fits.open(p) as hd:
                print(k,[h.shape for h in hd],flush=True)
        except Exception as e:
            print('image',type(e).__name__,str(e)[:80],flush=True)
            if getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
        time.sleep(5)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    a=p.parse_args()
    g,x=model()
    if a.live:
        fetch(ids)
        more(g,x)
