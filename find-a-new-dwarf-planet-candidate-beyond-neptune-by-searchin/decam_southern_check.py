"""Score the same preselected orbits in up to three independent southern images."""
from decam_ties import *
from contextlib import redirect_stdout
from io import StringIO
ref=Path('measurements')/'southern-more'
nums=[454911,562034,761877]
def freeze():
    for num in nums:
        if num==562034:continue
        w=bundle/str(num)
        p=ref/str(num)
        p.mkdir(exist_ok=True,parents=True)
        for name in ['exposure.csv','plans.csv','detectors.csv','chips.npz','wcs.json']:
            copyfile(w/name,p/name)
        stars=pd.concat([pd.read_csv(f) for f in sorted(w.glob('fixed-*.csv'))]).drop_duplicates('id')
        stars.to_csv(p/'references.csv',index=False)
def verify(p,full):
    d=pd.read_csv(saved/'obs.csv',dtype={'code':str,'source':str})
    s=pd.read_csv(saved/'seeds.csv')
    a=pd.read_csv(p/'plans.csv')
    if not full:
        s=s[s.trial.isin([57844,57845])]
    v=plan(s,d,pd.read_csv(p/'exposure.csv'))
    t=a.set_index('trial').loc[v.trial]
    c=['ra','dec','rms','mag','H','sigma']
    np.testing.assert_allclose(v[c],t[c],atol=.0001,rtol=1.e-6)
    assert list(v.selected)==list(t.selected)
def compare(nums=nums,full=False):
    frames=[]
    for num in nums:
        p=saved if num==562034 else ref/str(num)
        with redirect_stdout(StringIO()):
            verify(p,full)
            y=checks(p,p)
            b=calibrate(y,p,pd.read_csv(p/'references.csv'))
        t=neighbors(pd.read_csv(p/'references.csv'),y[y.trial==57835])
        print('dual peak',t[['trial','p','q','H','center0','peak0','offset','fixed','sepstar','ndet','deltamjd']].round(5).to_string(index=False))
        print('exposure',num,'usable',len(y),'p>0.01',sum(y.p>.01),'strong centers',sum(y.center0>5),'strong local peaks',sum(y.peak0>5),flush=True)
        print(y[y.trial.isin([57844,57845])][['trial','chip','gap','sigma','mag','margin','center0','peak0','offset']].round(3).to_string(index=False))
        if len(b):
            print('persistent counterparts',sum((b.match<1)&(b.offset<1.25)),'of',len(b))
            print(b[b.trial.isin([57844,57845])][['trial','name','match','span','offset']].round(3).to_string(index=False))
        frames.append(y.set_index('trial').sort_index())
    union=np.unique(np.concatenate([u.index for u in frames]))
    p=frames[0].p
    for y in frames[1:]:p=p.combine_first(y.p)
    print('union',len(union))
    for key in ['center','peak']:
        m=np.stack([u.reindex(union)[[key+str(k) for k in range(9)]].to_numpy() for u in frames])
        n=np.isfinite(m[:,:,0]).sum(axis=0)
        best=np.sort(np.where(np.isfinite(m),m,-np.inf),axis=0)
        for need in range(2,len(nums)+1):
            ok=n>=need
            print(key,'in',need,'or more',sum(ok),'best minimum',round(best[-need,ok,0].max(),3),
                'controls',best[-need,ok,1:].max(axis=0).round(3),'above 3',sum(best[-need,ok,0]>3))
            use=ok&(p.reindex(union).to_numpy()>.01)
            if use.any():print('p>0.01',sum(use),'best minimum',round(best[-need,use,0].max(),3))
            j=np.argmax(best[-need,:,0])
            print('trial',union[j],m[:,j,0].round(3))
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--freeze',action='store_true')
    parser.add_argument('--full',action='store_true')
    a=parser.parse_args()
    if a.freeze:freeze()
    compare(full=a.full)
