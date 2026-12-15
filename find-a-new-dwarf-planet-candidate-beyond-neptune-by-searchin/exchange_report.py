"""Replay the short Rubin / long DECam associations outside the COSMOS field."""
from pathlib import Path
import argparse
from exchange_follow import folder,dest,full,pd,np,Fit,AS,norm,vec,cols,json
from exchange import build as compile_code,combined,cones,screen,fit
from second_stack import mad

saved=Path('measurements')


def freeze():
    records=[];fits=[];positions=[]
    for p in sorted(folder.glob('[0-9]*/stats.json')):
        i=int(p.parent.name)
        if i==1:continue
        w=dest/p.parent.name
        s=json.loads(p.read_text())
        t=s.pop('counts')
        s.update(dict(zip(['pairs','triples','allowed','quartets','profiled'],t)))
        x=json.loads((w/'stats.json').read_text()) if s['fits'] else []
        s.update(trials=sum(z['trials'] for z in x),inside=sum(z['inside'] for z in x))
        s.update({'c'+str(k):sum(z['hits'][k] for z in x) for k in range(9)})
        records.append(s)
        if s['c0']>0:
            a=pd.read_csv(w/'fits.csv')
            assert len(a)==s['c0']
            b=pd.read_csv(p.parent/'fits.csv.gz')
            for r in a.itertuples():
                row=b.iloc[r.trial]
                assert row.ids==r.ids
                fits.append(dict(tile=i,trial=r.trial,extra=r.extra,source=r.source,ids=r.ids,rms=r.rms,
                                 sep=r.sep,epoch=row.epoch,**{k:row[k] for k in cols}))
            positions.append(pd.read_csv(w/'positions.csv'))
    assert len(records)==23
    pd.DataFrame(records).to_csv(saved/'exchange-counts.csv',index=False)
    pd.DataFrame(fits).to_csv(saved/'exchange-tests.csv',index=False)
    pd.concat(positions).drop_duplicates('id').to_csv(saved/'exchange-members.csv',index=False)
    w=dest/'023'/'check74'
    for k in ['centers','references','persistent','plane70-predictions','plane70-others','stamps']:
        p=w/(k+'.csv'+('.gz' if k=='persistent' else ''))
        pd.read_csv(p).to_csv(saved/('exchange-'+k+'.csv'),index=False)
    for k in ['requested','images']:
        pd.read_csv(w/'ps1'/(k+'.csv')).to_csv(saved/('exchange-'+k+'.csv'),index=False)
    s=np.load(w/'ps1'/'images.npz')
    a=s['stats']
    pd.DataFrame(dict(dx=s['offsets'][:,0],dy=s['offsets'][:,1],fixed=a[:,120],peak=a.max(axis=1),
                      mode=s['grid'][a.argmax(axis=1)])).to_csv(saved/'exchange-stack.csv',index=False)
    pd.read_csv(folder/'sensitivity'/'sensitivity.csv').to_csv(saved/'exchange-recovery.csv',index=False)


def report(pixels=False):
    def read(k):return pd.read_csv(saved/('exchange-'+k+'.csv'))
    counts=read('counts')
    print('fields',len(counts),counts.drop(columns=['tile','maxsep','limit']).sum().astype('int64').to_dict())
    a=read('tests')
    d=read('members').set_index('id')
    assert len(a)==counts.c0.sum()
    lib=compile_code()
    work=folder/'replay'
    work.mkdir(exist_ok=True)
    for j,r in a.iterrows():
        x=d.loc[r.ids.split()+[r.extra]].reset_index()
        center=cones()[int(r.tile)]
        da=x.iloc[:2]
        db=x.iloc[[3,2]].assign(tile='decam')
        tab,v=combined(da,db,center)
        q,c=screen(lib,v,2,0,1,work,175.)
        b=fit(q,tab,center)
        assert len(b)==1 and b.ids.iloc[0]==r.ids
        y=full(x,b.iloc[0])
        assert abs(y['rms']-r.rms)<1.e-4
        print('trial',r.tile,r.trial,r.extra,'rms',round(y['rms'],4),'arc',round(y['span'],2),'hold',y.get('hold'))
        if not (y.get('hold',100)<1):continue
        print('elements',y)
        seed=x.iloc[:4].copy()
        g=Fit(seed.mjd.values,seed.station.values.astype('S3'),seed.ra.values,seed.dec.values,
              np.where(seed.station.values=='X05',.15,.2),epoch=r.epoch,limits=(51000,63200))
        g.solve(r[cols].values.astype(float))
        point=x.iloc[4]
        pos,cov,_=g.predict(np.array([point.mjd]),point.station)
        print('four-point prediction',pos[0],AS*norm(vec(*pos[0])-vec(point.ra,point.dec)),
              'sigma',np.sqrt(np.linalg.eigvalsh(cov[0])))
        p=read('persistent')
        for k in x.itertuples():
            dist=AS*norm(vec(k.ra,k.dec)-vec(p.ra,p.dec))
            print(k.id,'persistent',min(dist,default=np.inf) if min(dist,default=np.inf)<3.6 else None)
        for key,g in read('centers').groupby('id'):
            v=g.set_index('kind')[['x','y']]
            print(key,'offset (px)',norm((v.loc['Difference']-v.loc['Template']).values))
        n=read('plane70-predictions')
        f=Fit(x.mjd.values,x.station.values.astype('S3'),x.ra.values,x.dec.values,
              np.where(x.station.values=='X05',.15,.2),epoch=y['epoch'],limits=(51000,63200))
        f.solve(np.array([y[k] for k in cols]))
        rd=f.predict(n.mid.values,'W84')[0]
        assert np.max(AS*norm(vec(*rd.T)-vec(n.ra0,n.dec0)))<.01
        z=n[(n.sep<1.)&(n.sigma<1.5)]
        print('extra W84',len(n),'tested',len(z),'days',z.mid.astype(int).nunique(),'within 1.5',sum(read('plane70-others').sep<1.5))
        if pixels:
            from fink_tests import retrieve,measure
            from exchange_background import center
            for name in x[x.station=='X05'].id:
                for k in ['Difference','Science','Template']:
                    print(center(name[1:],k))
            a=read('requested')
            for h in a.itertuples():retrieve(h,320,work)
            measure(f,a,work,'images',np.linspace(-3.,3.,241),
                    {'g':23.5,'r':22.7,'i':22.4,'z':22.3,'y':22.25})
    z=read('stack')
    print('PS1 images',len(read('requested')),'scored',len(read('images')),'usable',read('images').fixed.count())
    for k in ['fixed','peak']:
        print(k,z[k][0],sum(z[k][1:]>=z[k][0]),'of',len(z)-1)
    r=read('recovery')
    print('conditional recovery',r.refined.sum(),r.simulated.sum())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--pixels',action='store_true')
    a=p.parse_args()
    if a.freeze:freeze()
    report(a.pixels)
