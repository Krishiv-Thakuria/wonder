"""Freeze the December trail list and report how many tracks meet each filter."""
from rubin_overnight import *
from rubin_focus import saved

def report(freeze):
    if freeze:
        q=get(True)
        p=select(q)
        info=dict(rows=len(q),isolated=len(p),days=q.utc.astype(int).nunique(),selected=p.utc.astype(int).value_counts().to_dict())
        (saved/'dec-sample.json').write_text(json.dumps(info))
        for tag in ['motion.csv','trails.csv','positions.csv.gz']:
            d=pd.read_csv(area/f'recent-{tag}')
            d.to_csv(saved/('dec-'+tag.replace('.gz','')),index=False)
    print(json.loads((saved/'dec-sample.json').read_text()))
    a=pd.read_csv(saved/'dec-trails.csv')
    z=pd.read_csv(saved/'dec-motion.csv')
    d=pd.read_csv(saved/'dec-positions.csv')
    assert len(d)==sum(a.n) and set(a[a.likely].track)==set(z.track)
    m=measure(d)
    for key in ['vx','vy','rms','refx','refy','template']:
        assert np.allclose(m[key],a[key],atol=.0001)
    print('trails',len(a),'allowed',len(z),'low template',sum(z.template<1.1))
    for file in ['EW138-observed','dec-motion-object']:
        q=pd.read_csv(saved/(file+'.csv'))
        assert (q.ssobjectid==0).all() and len(q)==q.visit.nunique()==q.measurement_id.nunique()
        print(file,'distinct detections',len(q),'initial tracklets',d[d.measurement_id.isin(q.measurement_id)].oid.unique())

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    report(p.parse_args().freeze)
