"""Replay the archived cross-field forecasts and the independent image."""
from four_reach import *
from four_chip import prepare as chip,replay
from pathlib import Path
folder=Path('measurements')
def freeze(pixel=True):
    r,d,g=load()
    ex=all_visits()
    members=[]
    for i in [1,3]:
        s=sample(pd.read_csv(ROOT/'outer'/f'{i:03d}.csv.gz'),ex)
        members.append(s[s.id.isin(d.id)])
    data=pd.concat(members,ignore_index=True).drop_duplicates('id').set_index('id')
    for col in ['raerr','decerr','filter','ndet','err']:d[col]=data.loc[d.id,col].to_numpy()
    d.to_csv(folder/'border-positions.csv',index=False)
    pd.read_csv(cross/'edge-fit.csv').to_csv(folder/'border-fit.csv',index=False)
    records=[]
    hits=[]
    for which in ['edge','full']:
        b=pd.read_csv(cross/f'{which}-paths.csv.gz')
        for file in sorted((cross/which).glob('*/done.json')):
            v=json.loads(file.read_text())
            records.append(dict(mode=which,seeds=len(b),target=file.parent.name,rows=v['n'],
                  **{f'test{j}':x for j,x in enumerate(v['predictions'])},**{f'hit{j}':x for j,x in enumerate(v['hits'])}))
            p=file.parent/'hits.csv'
            if not p.exists():continue
            z=pd.read_csv(p)
            z=z[(z.control==0)&(z.dv<1.12)].copy()
            if not len(z):continue
            t=b.iloc[z.src.values]
            z['ids']=t.ids.to_numpy()
            hits.append(z.assign(mode=which,target=file.parent.name))
    pd.DataFrame(records).to_csv(folder/'border-totals.csv',index=False)
    pd.concat(hits,ignore_index=True).to_csv(folder/'border-forecasts.csv',index=False)
    if pixel:chip(500514,cross/'outside')
def report(pixel=True):
    def read(name):return pd.read_csv(folder/f'border-{name}.csv')
    a=read('totals')
    h=read('forecasts')
    for mode,x in a.groupby('mode'):
        f=h[h['mode']==mode]
        print(mode,len(x),x.seeds.iloc[0],x.drop(columns=['mode','target','seeds']).sum().to_dict())
        print('up to 1.12 mag',len(f),'after duplicate removal',len(f.drop_duplicates(['src','id'])))
        assert x.hit0.sum()==sum(f.dv<.95)
    d=read('positions')
    r=read('fit').iloc[0]
    z=h[(h['mode']=='edge')&(h.src==r.trial)&(h.target==r.target)].iloc[0]
    seed=d[d.id.isin(z.ids.split())]
    assert len(seed)==4 and set(d.id)==set(seed.id)|{z.id}
    g=fit(seed,r)
    p,c,_=g.predict([z.mjd],site)
    miss=AS*norm(vec(*p[0])-vec(z.ra,z.dec))
    print('forecast',z.id,miss,'sigma',np.sqrt(np.linalg.eigvalsh(c[0])[-1]),'outside',z.outside)
    assert abs(miss-r.pred)<.002
    f=fit(d,r)
    print('five-night fit',elements(f.state),'rms',f.rms)
    assert abs(f.rms-r.rms)<.0001
    for floor in [.15,.30]:
        w=np.hypot(np.maximum(d.raerr,d.decerr),floor).values
        a=f.__class__(d.mjd,site,d.ra,d.dec,w,epoch=r.epoch,limits=(55000.,61500.)).solve(f.state)
        print('floor',floor,a.chi2,chi2.sf(a.chi2,4))
    if pixel:replay(500514,(d,f))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--skip-image',action='store_true')
    a=p.parse_args()
    if a.freeze:freeze(not a.skip_image)
    report(not a.skip_image)
