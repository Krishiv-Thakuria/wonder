"""Check the two unmatched positions of every orbit with only one NSC counterpart."""
from movers_report import *
from stripe_deep import analyze


def targets():
    d=pd.read_csv(saved/'movers-observed.csv',dtype={'code':str})
    v=pd.read_csv(saved/'movers-repeat.csv')
    x=pd.read_csv(saved/'movers-tested.csv')
    s=d[(d.code=='645')&d.seed.isin(x[x.seasons>=3].seed)].copy()
    rep=v[(v.shiftdec==0)&(v.sep<.6)]
    s['match']=s.id.isin(rep.sloan)
    z=s[(s.groupby(['seed','extra']).match.transform('sum')==1)&(~s.match)].drop_duplicates('id')
    return z


def gather(d,path):
    q=[]
    if path.exists():q.append(pd.read_csv(path))
    for r in d.itertuples():
        if (ROOT/'halt').exists() or (folder/'stop').exists():return
        if any(r.id in x.id.values for x in q):continue
        try:
            x=analyze(r)
            if len(x):
                print(r.seed,r.id,x.sn.round(2).tolist(),flush=True)
                q.append(x)
                pd.concat(q,ignore_index=True).to_csv(path,index=False)
        except Exception as e:
            print(type(e).__name__,str(e)[:80],flush=True)
            if any(str(k) in str(e)[:10] for k in [401,403,429]):return
        time.sleep(13)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    a=p.parse_args()
    d=targets()
    path=saved/'movers-other.csv'
    print('positions',len(d),flush=True)
    if a.live:gather(d,path)
    h=pd.read_csv(path)
    print('measured',h.id.nunique(),'bands',len(h),'central above 5',h[h.sn>5].id.nunique(),flush=True)
    print(d[['seed','id']].merge(h.groupby('id').sn.max().rename('bright'),on='id',how='left').round(2).to_string(index=False))
