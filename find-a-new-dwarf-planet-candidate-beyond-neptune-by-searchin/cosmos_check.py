"""A five-point COSMOS orbit, an extra Rubin date and an image sensitivity test."""
from pathlib import Path
import argparse,json
import pandas as pd,numpy as np
from exchange_id import input_data,Fit,AS,norm,vec,cols,folder,dest
from exchange_follow import full
from exchange_images import recover,request,frames,score
from sky import basis

w=dest/'001'/'check5768'
saved=Path('measurements')
tag='cosmos-check'


def snapshot():
    a=pd.read_csv(dest/'001'/'fits.csv')
    a.to_csv(saved/'cosmos-trials.csv',index=False)
    d=pd.read_csv(dest/'001'/'positions.csv')
    d.to_csv(saved/'cosmos-all.csv',index=False)
    q=pd.read_csv(folder/'001'/'fits.csv.gz').iloc[a.trial].copy()
    q['trial']=a.trial.to_numpy()
    q.drop_duplicates('trial').to_csv(saved/'cosmos-starts.csv',index=False)
    s=json.loads((folder/'001'/'stats.json').read_text())
    s['later']=json.loads((dest/'001'/'stats.json').read_text())
    (saved/'cosmos-counts.json').write_text(json.dumps(s,indent=2)+'\n')
    for k in ['six','stamps','plane70-predictions','plane70-others','itf-test','ps1/requested','ps1/images']:
        pd.read_csv(w/(k+'.csv')).to_csv(saved/('cosmos-'+k.split('/')[-1]+'.csv'),index=False)
    a=np.load(w/'ps1'/'images.npz')
    z=a['stats']
    pd.DataFrame(dict(dx=a['offsets'][:,0],dy=a['offsets'][:,1],fixed=z[:,120],peak=z.max(axis=1),
                      mode=a['grid'][z.argmax(axis=1)])).to_csv(saved/'cosmos-stack.csv',index=False)


def fitted(x,r,epoch):
    return Fit(x.mjd.values,x.station.values.astype('S3'),x.ra.values,x.dec.values,
               np.where(x.station.values=='X05',.15,.2),epoch=epoch,limits=(51000,63200)).solve(r)


def inject(f,d,a,num=637212):
    out=w/'independent'
    (out/'support').mkdir(exist_ok=True,parents=True)
    z=a[a.expnum==num].copy()
    z['ra'],z['dec']=z.ra0,z.dec0
    r=z.iloc[0]
    assert r['filter']=='r'
    m=d.V.median()-.30
    print('expected r',m,'major axis (arcsec)',r.sigma)
    z.to_csv(out/'support'/(tag+'-pred.csv'),index=False)
    # Read the same cache as exchange_images.py. Use a distinct name for
    # the photometric results, so this replay cannot change that experiment.
    base='season-exchange-1-5768-'+str(num)
    file=request(base,r.ra,r.dec,size=144)
    import os
    cached=file.parent/('season-'+tag+'-'+str(num)+'.tgz')
    if not cached.exists():os.link(file,cached)
    frame=next(g for g in frames(file) if g[0]['expnum']==num)
    result=score(frame,[r.ra,r.dec])
    print('actual signal',result['sn'],'empirical flux error',result.get('err'),flush=True)
    pd.DataFrame([dict(target=True,expected=m,pred_exp=num,sigma=r.sigma,**result)]).to_csv(out/(tag+'-legacy.csv'),index=False)
    recover(tag,folder=out,fitted=(f,d))


def report(pixels=False,allfits=False):
    def read(name):return pd.read_csv(saved/('cosmos-'+name+'.csv'))
    counts=json.loads((saved/'cosmos-counts.json').read_text())
    print('matching',counts['counts'],'refined',counts['fits'])
    print('extra predictions inside',sum(r['inside'] for r in counts['later']),
          'hits',np.sum([r['hits'] for r in counts['later']],axis=0))
    a=read('trials')
    rows=read('all').set_index('id')
    seeds=read('starts').set_index('trial')
    print('trials',len(a),'omissions',a.hold.notna().sum(),'passing',sum(a.hold<1))
    for r in (a if allfits else a[a.hold.notna()]).itertuples():
        j=seeds.loc[r.trial]
        assert r.ids==j.ids
        x=rows.loc[r.ids.split()+[r.extra]].reset_index()
        result=full(x,j)
        assert abs(result['rms']-r.rms)<.0001
        if result.get('hold',np.inf)<1.:
            print('pass',r.trial,result['span'],result['seasons'],result['r'],result['inc'],result['H'],result['rms'],result['hold'])
            f=fitted(x,j[cols].values.astype(float),j.epoch)
            d=x
    z=read('six')
    point=z[~z.id.isin(d.id)].iloc[0]
    pred=f.predict(np.array([point.mjd]),'X05')[0][0]
    g=fitted(z,f.state,f.epoch)
    print('unselected Rubin observation',point.id,'miss',AS*norm(vec(*pred)-vec(point.ra,point.dec)),
          'joint rms',g.rms,'deltaV',np.ptp(z.V))
    h=read('itf-test')
    dt=(h.mjd.values-h.mjd.mean())*24.
    A=np.column_stack([np.ones(len(h)),dt])
    v=vec(h.ra,h.dec)
    u=vec(*f.predict(h.mjd.values,'X05')[0].T)
    for name,b in [('observed',v),('predicted',u)]:
        xy=(b-v[0])@basis(v[0])[:2].T*AS
        coeff=np.linalg.lstsq(A,xy,rcond=None)[0]
        print('RL00UJn',name,len(xy),'speed',norm(coeff[1]),'rms',np.sqrt(np.mean(norm(xy-A@coeff)**2)))
    q=read('plane70-predictions')
    use=q[(q.sep<1)&(q.sigma<1.5)]
    rd=f.predict(use.mid.values,'W84')[0]
    assert np.max(AS*norm(vec(*rd.T)-vec(use.ra0,use.dec0)))<.01
    print('DECam',len(use),'nights',use.mid.astype(int).nunique(),'near',sum(read('plane70-others').sep<1.5))
    q0=read('stack')
    print('PS1',len(read('requested')),len(read('images')),read('images').fixed.count())
    for c in ['fixed','peak']:print(c,q0[c][0],sum(q0[c][1:]>=q0[c][0]),'of',len(q0)-1)
    if pixels:inject(f,d,q)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--pixels',action='store_true')
    p.add_argument('--all',action='store_true')
    a=p.parse_args()
    if a.freeze:snapshot()
    report(a.pixels,a.all)
