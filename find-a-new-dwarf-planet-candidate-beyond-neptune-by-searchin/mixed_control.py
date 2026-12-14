"""Blindly relabel two known objects by night and add them to the real sky.

The original public archive stays unchanged. The scan and astrometric checks
read only the separate test directory. Decode provenance after all cuts.
"""
from sky import DATA,rows,AS,vec,norm,stations
from real_test import names
from duplicate import archive
from tracks import load
from triples import select
from pivot import Pivot,library
from all_fourth import run as scan
from quick import measure
from verify_visits import run as audit
from fourth import load_seeds
import numpy as np,pandas as pd
import os,sys,subprocess,shutil,time

def prepare():
    base=DATA/'mixed-control'
    base.mkdir(exist_ok=True)
    for filename in ['ObsCodes.html','de440s.bsp']:
        if not (base/filename).exists():shutil.copyfile(DATA/filename,base/filename)
    orig=rows()
    add=[]
    rng=np.random.default_rng(847)
    for episode,name in enumerate(names):
        a=archive(name).copy()
        a=a[np.isin(a['code'],list(stations()))]
        a=a[np.argsort(a['mjd'])]
        # Assign a different synthetic identifier after every half-day gap
        # or change of observatory. The search never uses the control key.
        new=np.r_[True,(np.diff(a['mjd'])>.5)|(a['code'][1:]!=a['code'][:-1])]
        labels=rng.choice(99999999,new.sum(),replace=False)
        a['name']=[('K%08d'%labels[x]).encode() for x in new.cumsum()-1]
        if len(np.unique(a['name']))!=new.sum():raise ValueError('bad labels')
        a['line']=np.arange(len(a))+100000000+episode*1000
        # Check if the public archive already contains coincident positions.
        matches=[]
        for code in np.unique(a['code']):
            b=orig[orig['code']==code]
            for r in a[a['code']==code]:
                q=b[abs(b['mjd']-r['mjd'])<2/86400]
                sep=AS*norm(vec(q['ra'],q['dec'])-vec(r['ra'],r['dec']))
                matches.extend(q['line'][sep<1].tolist())
        print('injection',name,len(a),'visits',new.sum(),'pre-existing within 2 s and 1 arcsec',matches,flush=True)
        add.append(a)
    if np.isin(orig['name'],np.concatenate(add)['name']).any():raise ValueError('identifier collision')
    with (base/'obs.bin').open('wb') as file:
        orig.tofile(file)
        np.concatenate(add).tofile(file)
    env=dict(os.environ,SKY_DATA=str(base.resolve()))
    for cmd in [['tracks.py'],['mixed_control.py','--scan']]:
        subprocess.run([sys.executable,'-u',*cmd],env=env,check=True)

def search():
    f=DATA/'mixed'
    f.mkdir(exist_ok=True)
    d=select(load()[0],.5)
    d.to_csv(f/'selected.csv',index=False)
    l=Pivot(d,maglim=6.5)
    l.fn=library()
    l.trials=0
    l.buffer=np.empty(300000,dtype='i8')
    cols=['i','j','k','epoch','loss','sep','H','x','y','z','vx','vy','vz']
    start=time.monotonic()
    print('selected visits',len(d),flush=True)
    for k in range(0,len(d),250):
        out=[]
        for j in range(k,min(len(d),k+250)):
            ids=l.pairs(j)
            out.extend(l.screen(j,ids[l.t[ids]<l.t[j]],ids[l.t[ids]>l.t[j]]))
        pd.DataFrame(out,columns=cols).to_csv(f/f'batch{k}.csv',index=False)
        print(k,l.trials,l.counts.tolist(),round(time.monotonic()-start,2),flush=True)
    scan('mixed')
    measure('mixed',16.)
    audit('mixed')
    decode()

def decode():
    f=DATA/'mixed'
    a,s=load_seeds('mixed')
    data=rows()
    ix=np.load(DATA/'obsid.npy')
    # Each visit contains a single station and a single label, and only
    # injections have the synthetic line-number range.
    def provenance(ids):
        line=data['line'][ids].astype('i8')
        return np.where(line<100000000,-1,(line-100000000)//1000)
    prov=provenance(ix[s.start.values])
    for i,name in enumerate(names):print('retained',name,int(sum(prov==i)))
    codes=prov[a[['i','j','k']].values]
    complete=(codes==codes[:,0,None]).all(axis=1)
    print('seed provenance','all real',sum((codes<0).all(axis=1)),
          'hybrid',sum(~complete),'single control',sum(complete&(codes[:,0]>=0)))
    e=pd.read_csv(f/'cube.csv')
    e['source']=provenance(e.row.values)
    val=pd.read_csv(f/'independent.csv')
    for key in ['joint','held']:val[key+'_rank']=val[key].rank(method='min')
    out=[]
    for r in val.itertuples():
        ident=np.r_[codes[r.seed],e[e.seed==r.seed].source.values]
        who=('background' if ident[0]<0 else names[ident[0]]) if len(set(ident))==1 else 'hybrid'
        out.append(who)
    val['decoded']=out
    val.to_csv(f/'decoded.csv',index=False)
    print('low joint and bound',val.groupby('decoded').size().to_dict())
    strict=val.query('joint<.3 and held<.5 and a>0 and radius>28')
    print('both gates',strict.groupby('decoded').size().to_dict())
    print('after visit veto',strict[strict.max90<2].groupby('decoded').size().to_dict())
    print(val[['seed','decoded','training','joint','held','joint_rank','max90','radius','years']].sort_values('joint').head(25).round(4).to_string(index=False))
if __name__=='__main__':
    if '--scan' in sys.argv:search()
    else:prepare()
