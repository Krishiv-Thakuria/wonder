"""Test the four new DELVE and NSC paths and the unused image in field 28."""
from delve_overlap import *
from four_chip import prepare as prep_chip, replay as image
from pathlib import Path
from pan_search import model as solve
def freeze_later():
    stats=[]
    frames=[]
    paths=[]
    for i in range(16,68):
        w=store/f'{i:03d}'
        a=json.loads((w/'stats.json').read_text())
        if 'n' not in a:continue
        assert a['tile']==i
        item={k:v for k,v in a.items() if k not in ['hits','counts','near']}
        item['near']=' '.join(a['near'])
        stats.append(dict(item,**{f'count{j}':n for j,n in enumerate(a['counts'])},
                         **{f'hit{j}':n for j,n in enumerate(a['hits'])}))
        if not a.get('results',0):continue
        paths.append(pd.read_csv(w/'orbits.csv').assign(tile=i))
        frames.append(pd.read_csv(w/'positions.csv').assign(tile=i))
    pd.DataFrame(stats).to_csv(saved/'delve-later-scan.csv',index=False)
    pd.concat(frames,ignore_index=True).to_csv(saved/'delve-later-points.csv',index=False)
    pd.concat(paths,ignore_index=True).to_csv(saved/'delve-later-fits.csv',index=False)
    prep_chip(205671,store/'028'/'check-288')
def test():
    s=pd.read_csv(saved/'delve-later-scan.csv')
    a=pd.read_csv(saved/'delve-later-fits.csv')
    b=pd.read_csv(saved/'delve-later-points.csv')
    print('fields',len(s),'out of 52','new',s.new.sum(),'trial counts',s.filter(regex='^count').sum().tolist())
    print('refined',s.refined.sum(),'predictions',s.predictions.sum(),'hits',s.filter(regex='^hit').sum().tolist())
    assert s.results.sum()==len(a)
    for _,r in a.iterrows():
        d=b[(b.tile==r.tile)&b.id.isin(r.ids.split())].sort_values('mjd')
        assert len(d)==d.mjd.astype(int).nunique()==d.expnum.nunique()==5
        g=solve(d,r,(54500.,61800.),site)
        assert abs(g.rms-r.rms)<.0002
        errs=[]
        for j,v in d.iterrows():
            u=solve(d.drop(j),r,(54500.,61800.),site)
            pred=u.predict([v.mjd],site)[0][0]
            errs.append(AS*norm(vec(*pred)-vec(v.ra,v.dec)))
        print('tile',r.tile,'r',round(elements(g.state)['r'],3),'RMS',round(g.rms,4),'held',np.round(errs,3),'H',round(r.H,2))
        assert abs(max(errs)-r.hold)<.025
        if r.tile==28:
            assert 205671 not in d.expnum.values
            image(205671,(d,g))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    if p.parse_args().freeze:freeze_later()
    test()
