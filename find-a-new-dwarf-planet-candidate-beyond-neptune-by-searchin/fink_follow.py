"""Test two Rubin alerts plus one old visit against the complete isolated file."""
import time,subprocess,argparse,json
import pandas as pd,numpy as np
from fink_archive import ROOT
from fink_pairs import sample
from fink_orbits import obs
from sky import DATA,rows,vec,basis,norm,AS,observer,tdb,elements,stations
from all_fourth import catalog
from bridge import keys
from quick import Rapid

def compile_grid():
    exe=(DATA/'fourth_fink').resolve()
    subprocess.run(['c++','-std=c++17','-O3','all_fourth.cpp','-o',exe],check=True)
    return exe

def select(seeds,alerts,old):
    # Favor bright candidates or at least three older positions.
    ii=seeds.i.values
    keep=((seeds.H<6.15)|((old.n.values[ii]>=3)&(old.code.values[ii]!='705')))
    keep&=(seeds.sep<2)&(seeds.loss<9.)
    return seeds[keep].reset_index(names='source')

def check_grid(exe,base,old,alerts,t,jobs):
    sfile=base/'selected.bin'
    stamp=base/'test.csv'
    if stamp.exists():return pd.read_csv(stamp)
    dates=np.column_stack([old.mjd.values[t.i.values],alerts.mjd.values[t.j.values],alerts.mjd.values[t.k.values]])
    np.column_stack([t[keys+['epoch']].values,dates]).astype('f8').tofile(sfile)
    tmp=stamp.with_suffix('.tmp')
    try:
        subprocess.run([exe,catalog(),sfile,tmp,'5','both',str(jobs)],check=True)
        with tmp.open('wb') as fp:
            fp.write(b'seed,row,gap,sep\n')
            for i in range(jobs):
                part=tmp.with_name(tmp.name+'.'+str(i))
                fp.write(part.read_bytes())
                part.unlink()
        tmp.replace(stamp)
    finally:
        sfile.unlink(missing_ok=True)
    return pd.read_csv(stamp)

def pack(a):
    v=vec(a['ra'],a['dec'])
    x=np.column_stack([tdb(a['mjd']),observer(a['mjd'],a['code']),v,basis(v)[:,:2].reshape(-1,6)])
    w=1/np.where(np.isin(a['code'],[b'X05',b'F52',b'W84',b'F51',b'T14',b'T09',b'568']),.14,.28)
    return x,w

def fit_matches(base,t,more,old,alerts,rapid):
    data=rows()
    ix=np.load(ROOT/'obsid.npy',mmap_mode='r')
    fink=obs(alerts)
    start=old.start.values
    n=old.n.values
    used=t.iloc[more.seed.unique()]
    selected={i:ix[start[i]:start[i]+n[i]] for i in np.unique(used.i)}
    rows_used=np.unique(np.r_[more.row.values,np.concatenate(list(selected.values()))])
    raw=data[rows_used]
    valid=np.isin(raw['code'],list(stations()))
    x,w=pack(np.r_[raw,fink])
    keep=[]
    rms=lambda a:np.mean(a*a)**.5
    states=t[keys].to_numpy()
    meta=t[['i','j','k']].to_numpy(int)
    epochs=t.epoch.to_numpy()
    result=[]
    # A chance neighbor should not veto an independent prediction. First
    # score all additional rows, then refit only the close ones together.
    count=0
    for seed,g in more.groupby('seed',sort=False):
        i,j,k=meta[seed]
        tr=np.r_[np.searchsorted(rows_used,selected[i]),j+len(raw),k+len(raw)]
        hold=np.searchsorted(rows_used,g.row.values)
        hold=hold[valid[hold]]
        if not len(hold):continue
        ids=np.r_[tr,hold]
        when=epochs[seed]
        try:
            state,err=rapid.fit(np.ascontiguousarray(states[seed]),when,x[ids],len(tr),w[ids])
            count+=1
            add=err[len(tr):]
            near=hold[add<.6]
            if not len(near) or rms(err[:len(tr)])>.35:continue
            full=np.r_[tr,near]
            st,post=rapid.fit(state,when,x[full],len(full),w[full])
            el=elements(st)
            if el['a']<=0 or el['r']<27 or rms(post)>.30:continue
            hit=raw[near]
            gap=np.min(abs(hit['mjd'][:,None]-[old.mjd.values[i],alerts.mjd.values[j],alerts.mjd.values[k]]),axis=1)
            result.append(dict(seed=seed,source=t.source.iat[seed],i=i,j=j,k=k,epoch=when,
                     label=old.name.iat[i],code=old.code.iat[i],training=rms(err[:len(tr)]),joint=rms(post),
                     held=rms(add[add<.6]),n=len(near),gap=gap.max(),H=t.H.iat[seed],**el,
                     name=' '.join(sorted(set(s.decode().strip() for s in hit['name']))),
                     more=json.dumps(rows_used[near].tolist()),**dict(zip(keys,st))))
        except (ValueError,np.linalg.LinAlgError,OverflowError):pass
    out=pd.DataFrame(result)
    if not len(out):out=pd.DataFrame(columns=['seed','label','joint','held','H','more'])
    out.to_csv(base/'fitted.csv',index=False)
    return count,out

def run(base,old,exe,rapid,jobs):
    start=time.monotonic()
    p=json.loads((base/'archive.json').read_text())
    if p['seeds']==0:
        p.update(selected=0,support=0,fit=0,keep=0)
    else:
        d=pd.read_csv(base/'alerts.csv')
        t=select(pd.read_csv(base/'archive.csv'),d,old)
        print(time.ctime(),base.name,'selected',len(t),flush=True)
        p.update(selected=len(t),support=0,fit=0,keep=0)
        if len(t):
            more=check_grid(exe,base,old,d,t,jobs)
            if len(more):
                p.update(support=more.seed.nunique())
                n,out=fit_matches(base,t,more,old,d,rapid)
                p.update(fit=n,keep=len(out))
                if len(out):
                    print(out.nsmallest(4,'held')[['seed','label','code','name','held','joint','gap','H']].round(4).to_string(index=False))
    (base/'verified.json').write_text(json.dumps(p))
    print(time.ctime(),base.name,'support',p['support'],'fit',p['fit'],'keep',p['keep'],'seconds',round(time.monotonic()-start,2),flush=True)

def watch(wait,jobs):
    end=time.monotonic()+wait
    exe=compile_grid()
    old=sample()
    rapid=Rapid(16.,'fink')
    failed=set()
    while True:
        for p in sorted(ROOT.glob('cone*/archive.json'),key=lambda p:p.stat().st_mtime):
            base=p.parent
            if base in failed or (base/'verified.json').exists():continue
            try:run(base,old,exe,rapid,jobs)
            except Exception as e:
                print('failure',base.name,repr(e)[:160],flush=True)
                failed.add(base)
        if time.monotonic()>=end:break
        time.sleep(35)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--wait',type=int,default=0)
    p.add_argument('--jobs',type=int,default=2)
    a=p.parse_args()
    watch(a.wait,a.jobs)
