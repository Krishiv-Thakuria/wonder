"""Fit sets of 4+ alerts near the same catalog designation, including pairs."""
import argparse,json,time
from fink_search import ROOT,np,pd
from fink_known import match,Catalog
from duplicate import archive

fields=(9,28,29,30,47,49)
def sets(all_fields=False):
    for p in sorted(ROOT.glob('cone*/profiles.csv')):
        if not all_fields and int(p.parent.name.split('_')[0][4:]) not in fields:continue
        f=pd.read_csv(p)
        if not len(f):continue
        a=pd.read_csv(p.parent/'alerts.csv')
        for name,g in f[(f.n_extra>0)&(f.distance<180)].groupby('match'):
            hits=[]
            for r in g.itertuples():
                extra=[i for i,sep in json.loads(r.extra) if sep<.6]
                if extra:hits.append(set([r.i,r.j,r.k]+extra))
            # Merge overlapping groups only if they already agree on a triple.
            while hits:
                h=hits.pop()
                while True:
                    ids=[i for i,k in enumerate(hits) if len(h&k)>=3]
                    if not ids:break
                    for i in ids[::-1]:h|=hits.pop(i)
                yield name,a.iloc[sorted(h)],p.parent

def run(all_fields=False):
    cat=Catalog()
    totals=[]
    for name,v,base in sets(all_fields):
        print(base.name,name,len(v),'alerts',flush=True)
        try:
            f=match(name,v,base,cat)
            label=name.replace(' ','_')
            z=pd.read_csv(base/(label+'-alerts.csv'))
            forecasts=pd.read_csv(base/(label+'-predict.csv'))
            a=archive(name)
            old=a[a['mjd']<v.mjd.min()-120]
            dt=v.mjd.max()-old['mjd'].min()
            totals.append(dict(name=name,cone=base.name,prior=len(old),span=np.ptp(old['mjd']),
              new=len(z),nights=1+np.sum(np.diff(z.mjd)>.4),joint=dt,rms=f.rms,held=z.heldNight.max(),
              before=forecasts.oldSigma.iloc[1],after=forecasts.newSigma.iloc[1]))
            pd.DataFrame(totals).to_csv(ROOT/'recoveries.csv',index=False)
        except Exception as e:
            print('failed',name,type(e).__name__,str(e)[:120],flush=True)
            time.sleep(10)
    print(pd.DataFrame(totals).round(4).to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--all-fields',action='store_true')
    p.add_argument('--download',action='store_true')
    a=p.parse_args()
    if a.download:
        from fink_archive import fetch,cones
        for j in fields:
            fetch(*cones()[j])
            time.sleep(30)
    else:run(a.all_fields)
