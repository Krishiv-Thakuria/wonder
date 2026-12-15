"""Look for evidence on independent DECam exposures in the DELVE/NSC search."""
from delve_across import store
from decaps_verify import model, available, all_visits, north_independent, argparse, ROOT
def run(i,k,e=None):
    w=store/f'{i:03d}'
    d,r,g=model(w,k)
    a=available(d,g,all_visits())
    sub=a[a['filter'].isin(['r','i','z','g'])&(a.gap>4)&(a.sep<.94)&(a.margin>.5)]
    p=w/f'check-{k}'
    p.mkdir(exist_ok=True)
    sub.to_csv(p/'plan.csv',index=False)
    print(i,k,len(sub),'visits')
    print(sub[['expnum','mid','filter','gap','sep','sigma','margin','exptime']].round(4).head(5).to_string(index=False),flush=True)
    if e is not None and not (ROOT/'halt').exists():
        north_independent.w=p
        north_independent.image(list(sub[sub.expnum==e].itertuples())[0])
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tile',type=int)
    p.add_argument('trial',type=int)
    p.add_argument('--exp',type=int)
    a=p.parse_args()
    run(a.tile,a.trial,a.exp)
