"""Reproduce fitted DECam orbits and audit the shifted fifth-night experiment."""
from north_all import *
from dense_validation import holdout
from galactic_follow import hits
import shutil

def freeze():
    s=[]
    for tag,src in [('wide',out),('dense',base/'dense')]:
        for f in sorted(src.glob('???/stats.json')):
            z=json.loads(f.read_text())
            if z['tile']>50:continue
            if tag=='wide' and z['tile'] in [0,1,2,3,5]:continue
            s.append(dict(group=tag,**z))
    data=pd.DataFrame(s)
    data.merge(fields(),on='tile').to_csv(saved/'outer-search.csv',index=False)
    d=pd.read_csv(saved/'outer-observed.csv')
    pd.DataFrame(hits(d,ROOT/'skybot')).to_csv(saved/'outer-objects.csv',index=False)
    for a,b in [('other-times.csv','predictions'),('dr10.csv','deep'),('support.csv','anchors')]:
        shutil.copyfile(w/a,saved/f'highlat-{b}.csv')
    z=pd.read_csv(w/'trials.csv')
    z[z.hold<1].to_csv(saved/'highlat-fit.csv',index=False)

def report():
    s=pd.read_csv(saved/'outer-search.csv')
    d=pd.read_csv(saved/'outer-observed.csv')
    a=pd.read_csv(saved/'outer-cases.csv')
    print('tiles',len(s),'distinct',s.tile.nunique(),'raw',s.raw.sum(),'selected',s.selected.sum(),'paired',s.paired.sum())
    print('groups',s.groupby('group')[['raw','wide','selected','refined','passes']].sum())
    print('included',s.tile.tolist())
    print('inside 4 sigma',a.inside4s.sum(),'5-point solutions',len(a),'objects',len(d))
    print(pd.read_csv(saved/'outer-objects.csv').to_string(index=False))
    for tag in ['highlat','outer']:
        z=pd.read_csv(saved/(tag+'-controls.csv'))
        passes=z[z.hold<1]
        y=passes.groupby('ctrl').size().reindex(range(9),fill_value=0)
        print('tiles',z.tile.unique(),'tests',len(z),'passing counts',y.tolist(),'offset mean',y[1:].mean())
    assert len(a)==s.passes.sum()
    for _,r in a.iterrows():
        p=d[(d.tile==r.tile)&(d['case']==r['case'])].sort_values('mjd')
        assert len(p)==5
        t=holdout(p,r.epoch,r[cols].to_numpy(float))
        print(r.tile,r['case'],'r',round(t['r'],3),'rms',round(t['rms'],4),'worst omitted',round(t['hold'],4))
        assert abs(t['rms']-r.rms)<1e-4 and abs(t['hold']-r.hold)<.005
    p=pd.read_csv(saved/'highlat-predictions.csv')
    print('other detections',p.tested.sum(),'times',len(p),'nights',p[p.inside].mjd.astype(int).nunique(),
        'min miss',p.closest.min(),'nearest in sigma',(p.closest/p.sigma).min())

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    if p.parse_args().freeze:freeze()
    report()
