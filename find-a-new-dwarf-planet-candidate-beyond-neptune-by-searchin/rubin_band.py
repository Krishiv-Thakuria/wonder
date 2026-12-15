"""Audit longer observing windows in the next thirty Rubin cones."""
from rubin_opjoin import *
from contextlib import redirect_stdout
from pathlib import Path
import io,json

known=[(64,0),(68,0),(69,0),(70,0),(71,0),(71,1),(72,0),(74,0),(76,0)]


def freeze():
    records=[]
    for i in range(52,82):
        w=stream/f'{i:03d}'
        if not (w/'sample.json').exists():
            a=json.loads((w/'empty.json').read_text())
            assert not a['received']
            records.append({**a,'kept':0,'seeds':0,'quadruples':0,'accepted':0,'endpoints':0,'kinematic':0})
            continue
        a,b,c=[json.loads((w/key).read_text()) for key in ['sample.json','op-seed.json','op-done.json']]
        records.append({**a,**c,'endpoints':b[0],'kinematic':b[1]})
    pd.DataFrame(records).to_csv(saved/'band-counts.csv',index=False)
    for key,tag in [('solutions','fit'),('observed','positions')]:
        d=pd.read_csv(stream/'073'/f'op-{key}.csv')
        d[d.case==0].to_csv(saved/f'band-73-{tag}.csv',index=False)


def test(i,k):
    d,x,b=load(i,k,'',False)
    p=to_obs(d)
    t=x.utc.astype(int)
    early=t<61300
    assert early.any() and (~early).any() and x.visit.is_unique
    g=solve(p,b[cols].values.astype(float),b.epoch)
    nom=offset(g,x)
    train=solve(np.r_[p,to_obs(x[early])],g.state,b.epoch)
    late=offset(train,x[~early])
    with redirect_stdout(io.StringIO()):u=join(i,k,b['name'],False)
    miss=[]
    for day,h in x.groupby(t):
        q=solve(np.r_[p,to_obs(x[t!=day])],u.state,b.epoch)
        miss.extend(offset(q,h).err)
    e=elements(u.state)
    H=x.V.median()-10.*np.log10(e['r'])
    a=dict(name=b['name'],tile=i,case=k,nold=len(d),old=np.ptp(d.utc),nnew=len(x),nights=t.nunique(),
        before=nom.err.max(),held=len(late),late=late.err.max(),late_sigma=late.sigma.max(),omit=max(miss),
        span=x.utc.max()-d.utc.min(),rms=u.rms,epoch=u.epoch,H=H,diam04=1329*10**(-H/5)/np.sqrt(.04),**e,**dict(zip(cols,u.state)))
    print(a['name'],len(x),round(a['rms'],4),'max late',round(a['late'],4),'max omission',round(max(miss),4),flush=True)
    return a


def report(live):
    a=pd.read_csv(saved/'band-counts.csv')
    print('fields',len(a),'empty',sum(a.received==0),a[['received','kept','endpoints','kinematic','seeds','quadruples','accepted']].sum().to_dict())
    p=saved/'band-associations.csv'
    if live:pd.DataFrame([test(i,k) for i,k in known]).to_csv(p,index=False)
    d=pd.read_csv(p)
    assert list(zip(d.tile,d.case))==known
    print(d[['name','old','nnew','before','held','late','late_sigma','omit','span','rms','H','diam04']].round(3).to_string(index=False))
    print('counts',d[['nold','nnew','nights','held']].sum().to_dict())
    q=pd.read_csv(saved/'band-73-fit.csv').iloc[0]
    print('unassigned',q[['n','days','span','r','q','H','rms','hold']].to_dict())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--refit',action='store_true')
    a=p.parse_args()
    if a.freeze:freeze()
    report(a.refit or a.freeze)
