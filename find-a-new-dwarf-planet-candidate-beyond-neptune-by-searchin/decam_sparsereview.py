"""Reproduce the test at 33 additional dates for the brightest sparse-field fit."""
from decam_sparseproof import archive,folder
from decam_sparsepredict import forecast
from decam_colortest import *
import shutil
def review(w,j,ex):
    u=w/f'independent-{j}'
    p=pd.read_csv(u/'plan.csv')
    m=forecast(w,j,ex).set_index('expnum')
    t=m.loc[p.expnum]
    assert len(p)==p.night.nunique()
    np.testing.assert_allclose(p[['pra','pdec','sig']],t[['pra','pdec','sig']],rtol=.0001)
    allrows=[]
    for start in range(0,len(p),16):
        d=p.iloc[start:start+16]
        z=pd.read_csv(u/f'objects-{start}.csv.gz')
        i,k=np.nonzero(abs(z.mjd.to_numpy()[:,None]-d.mjd.to_numpy())<.055)
        a=z.iloc[i].copy()
        a['expnum']=d.expnum.to_numpy()[k]
        a['sep']=AS*norm(vec(a.ra,a.dec)-vec(d.pra,d.pdec)[k])
        a['sigma']=d.sig.to_numpy()[k]
        allrows.append(a[a.sep<15.8])
    z=pd.concat(allrows,ignore_index=True)
    print('additional dates',len(p),'nearby',len(z),'smallest separation',z.sep.min())
    if len(z):print(z.nsmallest(4,'sep')[['id','expnum','sep','sigma']].round(4).to_string(index=False))
if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('--freeze',action='store_true')
    w=archive/'022'/'follow'
    if arg.parse_args().freeze:
        shutil.copytree(folder/'022'/'follow'/'independent-10',w/'independent-10',dirs_exist_ok=True)
    ex=pd.read_csv(archive/'visits.csv.gz')
    review(w,10,ex)
