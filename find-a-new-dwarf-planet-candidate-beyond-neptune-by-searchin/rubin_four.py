"""Recover each group of archive positions and check whether all share the orbit."""
from dad_four import augment,rows,matrices,Rapid,cols,elements,norm,seasons
from rubin_tap import *


def check(w):
    if not (w/'details.csv').exists():return
    b=pd.read_csv(w/'accepted.csv.gz')
    d=pd.read_csv(w/'details.csv',dtype={'name':str,'code':str}).rename(columns={'seed':'fit'})
    m=pd.read_csv(w/'measured.csv.gz',dtype={'name':str,'code':str})
    m,more=augment(rows(),m,d.row.unique())
    loc=dict(zip(m.id,m.index))
    mat,weights=matrices(m)
    fast=Rapid(9.,'recent4')
    cases=[]
    tested=set()
    for r in d.sort_values('sep').itertuples():
        ids=more[r.row]
        if not ids or (r.fit,ids) in tested:continue
        tested.add((r.fit,ids))
        x=b.iloc[int(r.fit)]
        source=x.ids.split()
        other=['I'+str(k) for k in ids]
        assert not set(other).intersection(source)
        j=np.array([loc[k] for k in source+other])
        obs=mat[j]
        seed=x[cols].values.astype(float)
        try:
            held=norm(fast.evaluate(seed,x.epoch,obs[len(source):])[:,:,0])
            state,res=fast.fit(seed,x.epoch,obs,len(j),weights[j])
        except (ValueError,np.linalg.LinAlgError):continue
        e=elements(state)
        rms=np.mean(res**2)**.5
        if not (rms<.50 and res.max()<1.4 and e['a']>0 and e['q']>8 and e['r']>29):continue
        t=m.mjd.values[j]
        gid=m.name.values[j][np.flatnonzero(m.id.values[j].astype(str).astype('U1')=='R')[0]]
        y=dict(fit=int(r.fit),seed=int(x.seed),name=gid,mpc=r.name,n=len(j),m=len(ids),
               seasons=len(np.unique(seasons(t,m.ra.values[j[0]]))),arc=np.ptp(t),extra=' '.join(other),
               code=r.code,sep=r.sep,held=held.max(),training=x.rms,rms=rms,worst=res.max(),H=x.H,
               epoch=x.epoch,ids=x.ids,**e,**dict(zip(cols,state)))
        cases.append(y)
    print(w.name,'coincidences',len(d),'tested',len(tested),'passing',len(cases),flush=True)
    if cases:
        z=pd.DataFrame(cases)
        z.to_csv(w/'verified.csv',index=False)
        print(z[['name','mpc','n','m','rms','arc','r','q','inc','H','held','seasons']].round(3).head(15).to_string(index=False),flush=True)
        m[m.id.isin(set(' '.join(z.ids+' '+z.extra).split()))].to_csv(w/'support.csv',index=False)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('folders',nargs='+')
    for f in p.parse_args().folders:check(base/f)
