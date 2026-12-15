"""Reproduce the excess of false associations from a real TNO in a crowded field."""
from delve_across import *
from proximity import state
from orbit import Fit
from sky import elements
from four_external import fit
import gzip
saved=Path('measurements')
def freeze():
    path=store/'009'
    for label in ['orbits','positions','hits','test']:
        data=(path/(label+'.csv')).read_bytes()
        (saved/f'ee367-{label}.csv.gz').write_bytes(gzip.compress(data,mtime=0))
    cat=Catalog()
    j=np.flatnonzero(cat.name=='2016 EE367').item()
    r=dict(name=cat.name[j],epoch=cat.t[j],**dict(zip(cols,state(cat,j))))
    pd.DataFrame([r]).to_csv(saved/'ee367-state.csv',index=False)
    stats=[]
    for i in range(16):
        data=json.loads((store/f'{i:03d}'/'stats.json').read_text())
        if 'n' not in data:continue
        info={k:v for k,v in data.items() if k not in ['hits','counts','near']}
        info['near']=' '.join(data['near'])
        stats.append(dict(info,**{f'count{j}':n for j,n in enumerate(data['counts'])},
                          **{f'hit{j}':n for j,n in enumerate(data['hits'])}))
    pd.DataFrame(stats).to_csv(saved/'ee367-screen.csv',index=False)
def replay():
    def table(tag):return pd.read_csv(saved/f'ee367-{tag}.csv.gz')
    stats=pd.read_csv(saved/'ee367-screen.csv')
    print('fields',len(stats),stats.tile.tolist())
    print('sum',stats.drop(columns=['near','tile']).sum().to_dict())
    print('others',stats[stats.tile!=9].filter(regex='^hit').sum().to_dict())
    a=table('orbits')
    d=table('positions').set_index('id')
    b=table('test').set_index('trial')
    h=table('hits')
    x=h[h.control==0].copy()
    assert x.groupby('trial').size().index.equals(b.sort_index().index)
    assert (h.groupby('control').size().reindex(range(9),fill_value=0).values==stats[stats.tile==9].filter(regex='^hit').values[0]).all()
    z=pd.read_csv(saved/'ee367-state.csv').iloc[0]
    f=Fit(d.mjd,site,d.ra,d.dec,.14,epoch=z.epoch)
    pos=f.evaluate(z[cols].values.astype(float),f.t,f.obs)[0]
    d['sep']=AS*norm(pos-f.v)
    known=set(d.index[d.sep<.5])
    print('closest',d.nsmallest(5,'sep')[['mjd','expnum','sep']].round(4).to_string())
    print('next',min(d.sep[d.sep>=.5]),'closest new',min(d.sep[d.field=='new']))
    x['seed']=b.ids.loc[x.trial].map(lambda v:len(set(v.split())&known)).to_numpy()
    x['extra']=x.id.isin(known)
    print('overlap',x.groupby(['seed','extra']).size().to_dict())
    counts=a.ids.map(lambda v:len(set(v.split())&known))
    print('fits',counts.value_counts().to_dict(),'best hold',a.hold.min())
    assert (counts==4).all()
    for _,r in a.nsmallest(1,'rms').iterrows():
        u=d.loc[r.ids.split()]
        g=fit(u,r)
        print('best rms',r.trial,g.rms,'q',elements(g.state)['q'])
        assert abs(g.rms-r.rms)<.001
    left=x[(x.seed==0)&~x.extra]
    for item in left.itertuples():
        r=b.loc[item.trial]
        u=d.loc[r.ids.split()+[item.id]]
        try:
            g=fit(u,r)
            el=elements(g.state)
            held=[]
            for day,rows in u.groupby(u.mjd.astype(int)):
                y=fit(u[u.mjd.astype(int)!=day],r)
                rd,c,_=y.predict(rows.mjd.values,site)
                held.append(max(AS*norm(vec(*rd.T)-vec(rows.ra,rows.dec))))
            H=np.median(u.V-5*np.log10(el['r']*norm(g.state[:3]-g.obs)))
            print('other match',item.trial,'H',round(H,3),'hold',round(max(held),2),'rms',round(g.rms,4),'a',round(el['a'],3),'q',round(el['q'],3),'nights',u.mjd.astype(int).nunique())
        except (ValueError,OverflowError,np.linalg.LinAlgError) as err:print('other fit failed',item.trial,str(err)[:83])
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    a=p.parse_args()
    if a.freeze:freeze()
    replay()
