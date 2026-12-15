"""Look for persistent Legacy Surveys DR10 light at the DR3-unmatched Gaia crossings."""
from gaia_screen import *
from stripe_deep import analyze

def candidates():
    a,b,d=load()
    z=pd.read_csv(saved/'gaia4-stars.csv')
    q=d[~d.index.isin(z[(z['shift']==0)&(z.sep<.6)].row)].copy()
    q['id']='DR4G'+q.index.astype(str)
    return q

def gather():
    rows=[]
    for u in candidates().itertuples():
        if (ROOT/'halt').exists() or (store/'stop').exists():return
        start=time.monotonic()
        try:
            q=analyze(u)
            if len(q):
                q['row']=u.Index
                rows.append(q)
                print(u.id,q.sn.round(1).tolist(),flush=True)
            else:print('empty',u.id,flush=True)
        except Exception as e:
            print(u.id,type(e).__name__,str(e)[:80],flush=True)
            if any(str(k) in str(e)[:10] for k in [401,403,429]):return
        if rows:pd.concat(rows,ignore_index=True).to_csv(store/'images.csv',index=False)
        if time.monotonic()-start>1:time.sleep(15)
    pd.concat(rows,ignore_index=True).to_csv(saved/'gaia4-images.csv',index=False)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    if p.parse_args().live:gather()
    im=pd.read_csv(saved/'gaia4-images.csv')
    match=im[(im.sn>5)&(im.sep<.6)].groupby('row').size()
    print('covered',im.row.nunique(),'central',len(match),'two bands',(match>=2).sum())
