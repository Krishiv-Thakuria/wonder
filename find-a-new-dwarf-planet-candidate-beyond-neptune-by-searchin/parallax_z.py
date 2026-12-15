"""Check the three-apparition solver in ZTF alert groups on the same sky."""
from parallax3 import *
import ztf_multi as z
folder=work/'ztf'
def filter_known(i,d):
    # Thin repeated exact prior identifications for the brightest known
    # objects, reducing their combinatorial weight while preserving controls.
    import json
    table=json.loads((z.dest/f'{i:03d}'/'tests.json').read_text())
    prior={}
    for item in table:
        if item.get('catmax',999)>1.5:continue
        for key in item['ids'].split():prior[key]=item['nearest']
    w=d.id.map(prior)
    retain=w.isna()|(d.assign(body=w).groupby(['body','year']).cumcount()<2)
    return d[retain].copy().reset_index(drop=True)
def one(i,fn):
    import json
    from ztf_pluto import separation
    d,y=z.measure(i)
    a=z.select(d)
    a=a[separation(a)>1.5].copy()
    b=filter_known(i,a)
    center=z.grid()[i][:2]
    print('tile',i,'measured',len(d),'selected',len(a),'initial',len(b),flush=True)
    f=folder/f'{i:03d}'
    f.mkdir(exist_ok=True)
    q,n=search(fn,b,np.ones(len(b)),center,'I41',f,sigma=.205,low=34.,Hlim=6.4,loss=28.)
    h=translate(q,b,center,'I41')
    print('counts',n.tolist(),'refined',len(h),flush=True)
    if len(h):
        h.to_csv(f/'seeds.csv.gz',index=False)
        seed=b[b.id.isin(' '.join(h.ids).split())].copy()
        y[y.oid.isin(seed.id)].to_csv(f/'alerts.csv',index=False)
        seed.to_csv(f/'means.csv',index=False)
        print(h.nsmallest(3,'loss')[['ids','radius','H','loss']].round(4).to_string(index=False),flush=True)
    (f/'stats.json').write_text(json.dumps(dict(tile=i,raw=len(d),selected=len(a),seeds=len(b),counts=n.tolist(),refined=len(h))))
def run(minutes):
    fn=library(folder)
    end=time.monotonic()+minutes*60
    while True:
        for p in sorted(z.work.glob('???.json')):
            if (ROOT/'halt').exists() or (work/'stop').exists():return
            if (folder/p.stem/'stats.json').exists():continue
            one(int(p.stem),fn)
        if time.monotonic()>end:return
        time.sleep(53)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=float,default=0.)
    run(p.parse_args().minutes)
