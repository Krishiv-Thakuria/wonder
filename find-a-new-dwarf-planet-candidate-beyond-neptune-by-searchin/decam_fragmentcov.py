"""Compare individual source residuals with both axes of an orbital prediction."""
from decam_fragmentthird import *
from sky import basis

def distance(f,y,extra=.2):
    rd,c,_=f.predict(y.mjd.to_numpy(),y.code.to_numpy())
    u=vec(*rd.T)
    delta=AS*np.einsum('nij,nj->ni',basis(u)[:,:2],vec(y.ra,y.dec)-u)
    w,b=np.linalg.eigh(c)
    r=np.einsum('nij,ni->nj',b,delta)
    sigma=np.sqrt(np.maximum(0.,w)+extra**2+y.sig.to_numpy()[:,None]**2)
    z=y.assign(short=r[:,0],long=r[:,1],minor=sigma[:,0],major=sigma[:,1],
               sep=norm(delta),score=norm(r/sigma)).sort_values('score')
    return z

def retest(f,z,y):
    a=distance(f,y)
    print(a[['objectid','expnum','V','sep','short','long','minor','major','score']].head(6).round(3).to_string(index=False))
    for idx in a[a.score<5.].index:
        d=pd.concat([z,y.loc[[idx]]],ignore_index=True)
        g=Fit(d.mjd,d.code.to_numpy(),d.ra,d.dec,d.sig,epoch=f.epoch,limits=(55000.,62000.)).solve(f.state)
        q=distance(g,y[y.expnum!=y.loc[idx,'expnum']])
        print('augment',idx,'fit',g.rms,'max',max(norm(g.res)),'e',elements(g.state)['e'],'other closest',q.sep.min(),'best ratio',q.score.min())
    return a
def run():
    ex=all_visits()
    for k,name in cases[::-1]:
        p=store/'13'/f'track-{k}'/'long'
        w=p/'predictions'
        if not (w/'measure.csv.gz').exists():continue
        f,z=fit(*series(p,name))
        if k==0:
            b=pd.read_csv(p/'arc.csv',dtype={'code':str}).assign(sig=.25)
            f=compare(f,z,b)
            z=pd.concat([z,b],ignore_index=True)
        y=pd.read_csv(w/'measure.csv.gz')
        y=timed(y[y.exposure.isin(ex.exposure)],ex).assign(code='W84')
        retest(f,z,y).to_csv(w/'residual.csv',index=False)
if __name__=='__main__':run()
