"""Recover names for short Rubin pairs using the original MPC astrometry."""
from rubin_decaprofile import *
from rubin_nd189 import fit,test,original
from decam_angularreverse import rank,epochs
from sky import DATA
def find():
    t=pd.read_csv(w/'bounds.csv').set_index('trial')
    a=pd.read_csv(w/'alerts.csv.gz')
    c=Catalog()
    last,span=epochs()
    for k,r in t.iterrows():
        if stop():return
        file=w/f'prior-{k}.csv'
        if file.exists():continue
        x=a[a.cluster.isin([r.start,r.end])]
        b=rank(x,c,last,span,4.,'X05')
        if b is not None:b.to_csv(file,index=False)

def check(path):
    a=pd.read_csv(path/'known.csv',dtype={'code':str})
    b=pd.read_csv(path/'alerts.csv')
    s=pd.read_csv(path/'state.csv').iloc[0]
    assert b.measurement_id.is_unique and b.cluster.nunique()==2
    same=a[a.code=='X05']
    if len(same):assert np.min(abs(b.utc.to_numpy()[:,None]-same.mjd.to_numpy()))>3./86400
    old=fit(a,s)
    pure=test(old,b)[0]
    errors=[]
    for _,h in b.groupby('cluster'):
        obs=pd.concat([a,b[~b.index.isin(h.index)]],ignore_index=True)
        f=fit(obs,s)
        errors.extend(test(f,h)[0])
    x=pd.concat([a,b],ignore_index=True)
    f=fit(x,s)
    q=elements(f.state)
    ok=max(errors)<1.05 and f.rms<.30 and q['e']<1 and q['q']>14 and q['r']>25.
    return dict(name=s['body'],trial=s.trial,old=len(a),new=len(b),span=x.mjd.max()-x.mjd.min(),original=max(pure),
        held=max(errors),rms=f.rms,maxres=norm(f.res).max(),H=b.V.median()-10*np.log10(q['r']),
        **q,ok=ok,epoch=f.epoch,**dict(zip(statecols,f.state)))

def audit():
    t=pd.read_csv(w/'bounds.csv').set_index('trial')
    a=pd.read_csv(w/'alerts.csv.gz')
    c=Catalog()
    for k,r in t.iterrows():
        if stop():return
        path=w/f'prior-{k}.csv'
        if not path.exists():continue
        z=pd.read_csv(path)
        for u in z[(z.rms<.45)&(z.proxy<.85)&(z.source<.8)].itertuples():
            name=u.body
            p=w/'names'/str(k)
            if (p/'record.csv').exists():continue
            p.mkdir(parents=True,exist_ok=True)
            live=not (DATA/(name.replace(' ','_')+'.obs80')).exists()
            print('testing',k,name,flush=True)
            y=original(name).assign(sig=.16)
            j=np.flatnonzero(c.name==name).item()
            b=a[a.cluster.isin([r.start,r.end])].assign(code='X05').copy()
            b.to_csv(p/'alerts.csv',index=False)
            y.to_csv(p/'known.csv',index=False)
            pd.DataFrame([dict(body=name,trial=k,epoch=c.t[j],**dict(zip(statecols,state(c,j))))]).to_csv(p/'state.csv',index=False)
            result=check(p)
            print(k,name,result['ok'],np.round([result[j] for j in ['original','held','rms','r','H']],4),flush=True)
            pd.DataFrame([result]).to_csv(p/'record.csv',index=False)
            if live:time.sleep(70)
if __name__=='__main__':
    import sys
    if '--find' in sys.argv:find()
    else:audit()
