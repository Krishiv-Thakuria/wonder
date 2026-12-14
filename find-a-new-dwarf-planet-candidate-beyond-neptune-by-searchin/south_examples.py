"""Replay the sparse DECam candidates and the evidence against each."""
import argparse,json,shutil
from pathlib import Path
import numpy as np,pandas as pd
from sky import vec,norm,AS,basis
from south_edge import dest,cols,ROOT,holdout
from south_audit import passing
from orbit import Fit

examples=[32,42,104]
saved=Path('measurements')


def freeze():
    cases=[];positions=[];support=[];skybot=[];stats=[]
    for i in examples+[103]:
        w=dest/f'{i:03d}'
        info=json.loads((w/'stats.json').read_text())
        stats.append(info)
        for j,s,d in passing(i):
            cases.append(dict(tile=i,trial=j,**s.to_dict()))
            positions.append(d.assign(tile=i))
            if i==103:continue
            folder=w/f'fit{j}'
            prefix=f'edge-{i}-{j}-'
            for p in folder.glob(prefix+'*.csv'):
                shutil.copyfile(p,saved/p.name)
            q=pd.read_csv(folder/'nearest.csv')
            dt=abs(q.mjd.values[:,None]-d.mjd.values)
            z=q[(np.min(dt,axis=1)<.055)&(np.min(dt,axis=1)>.0004)&(q.sep<2.5)]
            if len(z):support.append(z.assign(tile=i))
            m=pd.read_csv(folder/'matches.csv')
            for e in m.itertuples():
                txt=(ROOT/'skybot'/(e.source+'.txt')).read_text()
                line=next(line for line in txt.splitlines() if '| '+e.object+' |' in line)
                raw=[x.strip() for x in line.split('|')]
                skybot.append(dict(tile=i,src=e.source,name=e.object,reported_error=float(raw[6]),
                                    vmag=float(raw[5]),offset=float(raw[7]),east=float(raw[8]),north=float(raw[9])))
    pd.DataFrame(cases).to_csv(saved/'edge-paths.csv',index=False)
    pd.DataFrame(skybot).to_csv(saved/'edge-asteroids.csv',index=False)
    pd.concat(positions).drop_duplicates(['tile','id']).to_csv(saved/'edge-positions.csv',index=False)
    pd.concat(support).to_csv(saved/'edge-support.csv',index=False)
    (saved/'edge-examples.json').write_text(json.dumps(stats,indent=2)+'\n')


def replay():
    a=pd.read_csv(saved/'edge-paths.csv')
    b=pd.read_csv(saved/'edge-positions.csv')
    m=pd.read_csv(saved/'edge-asteroids.csv')
    y=pd.read_csv(saved/'edge-support.csv')
    g=set(pd.read_csv(saved/'gonggong.csv').id)
    for z in json.loads((saved/'edge-examples.json').read_text()):
        assert z['passes']==sum(a.tile==z['tile'])
    for _,s in a.iterrows():
        i=int(s.tile)
        d=b[b.tile==i].set_index('id').loc[s.ids.split()].sort_values('mjd').reset_index()
        f=holdout(d,s.t0,s[['initial_'+k for k in cols]].to_numpy(dtype=float))
        np.testing.assert_allclose([s.r,s.rms,s.hold],[f['r'],f['rms'],f['hold']],atol=2.e-5)
        assert f['hold']<1.
        if i==103:
            assert set(d.id)<=g
            continue
        print('case',i,'arc',np.ptp(d.mjd),'RMS',s.rms,'hold',s.hold,'au',s.r,'q',s.q,'inc',s.inc)
        fit=Fit(d.mjd.values,'W84',d.ra.values,d.dec.values,.2,epoch=s.epoch,
                limits=(54500,61900)).solve(s[cols].values.astype(float))
        for r in m[m.tile==i].itertuples():
            p=d[d.id==r.src].iloc[0]
            rates=np.array([r.east,r.north])
            print(r.name,'offset',r.offset,'rate',norm(rates),'delta V',r.vmag-p.V)
            nearby=y[(y.tile==i)&(abs(y.mjd-p.mjd)<.05)]
            if not len(nearby):continue
            obs=vec(p.ra,p.dec)
            plane=basis(obs)[:2]
            dt=24*(nearby.mjd.values-p.mjd)
            xy=(vec(nearby.ra,nearby.dec)-obs)@plane.T*AS
            if len(dt)==2:
                assert min(dt)<0<max(dt)
                line=np.linalg.solve(np.column_stack([np.ones(2),dt]),xy)
                rate=line[1]
                print('interpolated miss',norm(line[0]))
            else:rate=xy[0]/dt[0]
            tm=np.array([p.mjd-.01,p.mjd+.01])
            rd=fit.predict(tm,'W84')[0]
            expected=(vec(*rd[1])-vec(*rd[0]))@plane.T*AS/.48
            print('observed',rate,norm(rate),'distant',expected,norm(expected))
            assert norm(rate)>10 and norm(expected)<3
        if i==42:continue
        tag=f'edge-{i}-{int(s.trial)}'
        trials=pd.read_csv(saved/(tag+'-injections.csv'))
        pred=pd.read_csv(saved/(tag+'-test.csv'))
        for o in trials.itertuples():
            row=pred[pred.expnum==o.exp].iloc[0]
            assert min(abs(row.mid-d.mjd))>3
            xy=fit.predict(np.array([row.mid]),'W84')[0][0]
            np.testing.assert_allclose(xy,[row.ra,row.dec],atol=1.e-6,rtol=0.)
            print('image',o.exp,round(o.observed,3),o.nominal_gt5,o.dim_gt5,o.n)
    print('Gonggong passing sets',sum(a.tile==103),'positions',sum(b.tile==103))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    if p.parse_args().freeze:freeze()
    replay()
