"""Summarize independent screens without treating a weak prediction as a rejection."""
from gaia_hold import *
from gaia_ground import targets
import shutil,json

def report(freeze):
    p=saved/'gaia4-counts.json'
    if freeze:shutil.copyfile(store/'counts.json',p)
    print(json.loads(p.read_text()))
    a,b,d=load()
    stars=pd.read_csv(saved/'gaia4-stars.csv')
    y=pd.read_csv(saved/'gaia4-links-rates.csv')
    v=targets()
    z=pd.read_csv(saved/'gaia4-ground.csv')
    h=pd.read_csv(saved/'gaia4-holds.csv')
    im=pd.read_csv(saved/'gaia4-images.csv')
    known=pd.read_csv(saved/'gaia4-known-rates.csv')
    fixed=stars[(stars['shift']==0)&(stars.sep<.6)]
    print('passed',len(a),'transits',len(d),'measured G',d.mag.count(),'unique ground visits',v.label.nunique())
    print('DR3 close',len(fixed),'matched solutions',a.gaia.isin(fixed.row).sum())
    print('ground repeats',z[z.sep<.6].groupby('shift').label.nunique().to_dict())
    print('known controls',len(known),'3sigma',sum(known.z>3),'5sigma',sum(known.z>5))
    left=a[~a.gaia.isin(fixed.row)]
    for cut in (3.,5.):
        r=left[~left.gaia.isin(y[y.z>cut].row)]
        print('cut',cut,'fits',len(r),'unique',r.gaia.nunique(),'transits',r.gaia.unique())
    assert set(zip(h.seed,h.extra))==set(zip(r.seed,r.extra))
    assert (h.groupby(['seed','extra']).size()==3).all()
    print('omitted seasons',len(h),'status',h.status.value_counts().to_dict())
    print(h.groupby(['seed','extra']).miss.max().describe())
    print('remaining spacecraft transits and stack scores')
    print(im[im.row.isin(r.gaia)].pivot(index='row',columns='band',values='sn').round(2))
    print('measured G for remaining',d[d.index.isin(r.gaia)].mag.count())

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    report(p.parse_args().freeze)
