"""Check independent five-night sets against displaced fifth measurements."""
from decaps_null import *
import shutil
scope='groups-11-16800'
def pack():
    w=strip/scope
    for k in ('input','seeds'):
        shutil.copyfile(w/f'null-{k}.csv.gz',dest/f'decaps-null-{k}.csv.gz')
    a=pd.concat([pd.read_csv(w/f'null-{j}.csv') for j in range(9)],ignore_index=True)
    a.to_csv(dest/'decaps-null.csv.gz',index=False,compression={'method':'gzip','mtime':0})
def verify(all_cases=False):
    b=pd.read_csv(dest/'decaps-null-input.csv.gz',dtype={'expnum':str}).set_index('id')
    s=pd.read_csv(dest/'decaps-null-seeds.csv.gz').set_index('trial')
    a=pd.read_csv(dest/'decaps-null.csv.gz')
    hits=pd.read_csv(dest/'decaps-hits.csv.gz')
    hits=hits[hits.scope==scope]
    for c,x in a.groupby('control'):
        seen=set()
        expected=set()
        for r in hits[hits.control==c].itertuples():
            ids=s.loc[r.trial].ids.split()+[r.id]
            tag=' '.join(sorted(ids) if c==0 else sorted(ids[:-1])+[ids[-1]])
            if tag in seen:continue
            seen.add(tag)
            d=b.loc[ids]
            ex=' '.join(d.expnum).split()
            if d.mjd.astype(int).nunique()==5 and len(set(ex))==len(ex):
                expected.add((r.trial,r.id,tag))
        assert len(x)==len(expected) and expected==set(zip(x.trial,x.id,x.ids))
        assert ((x.ok==1)==((x.rms<.4)&(x.q>5)&x.miss.notna())).all()
        good=x[x.miss<1.]
        print('shift',offsets[c].tolist(),'tested',len(x),'bound',sum(x.ok),'predict',len(good),
              'RMS < .18',sum(good.rms<.18),'min RMS',round(good.rms.min(),4),
              'q > 25',sum(good.q>25.),'min miss',round(good.miss.min(),4),flush=True)
        for _,r in (x if all_cases else good).iterrows():
            seed=s.loc[r.trial]
            d=b.loc[seed.ids.split()+[r.id]].copy()
            if c:
                xy=project(d.loc[[r.id],['ra','dec']].values,center)
                d.loc[r.id,['ra','dec']]=unproject(xy-offsets[c],center)[0]
            d=d.sort_values('mjd')
            lim=(54500.,61800.)
            f=solve(d,seed,lim,site)
            e=elements(f.state)
            assert abs(f.rms-r.rms)<.00025
            assert bool(r.ok)==(f.rms<.4 and e['a']>0 and e['q']>5)
            if not r.ok:continue
            errs=[]
            for j,v in d.iterrows():
                g=solve(d.drop(j),seed,lim,site)
                pred=g.predict([v.mjd],site)[0][0]
                errs.append(AS*norm(vec(*pred)-vec(v.ra,v.dec)))
            assert abs(max(errs)-r.miss)<.006+.0002*r.miss,(r.trial,r.miss,max(errs))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--all',action='store_true')
    z=p.parse_args()
    if z.freeze:pack()
    verify(z.all)
