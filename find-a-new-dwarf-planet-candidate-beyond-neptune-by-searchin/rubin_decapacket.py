"""Reproduce the Rubin two-night identification tests, without loading survey fields."""
from rubin_decanames import *
from rubin_decadrift import read
from pathlib import Path
import shutil
packet=Path('measurements/rubin-days')

def more():
    d=read()
    t,k=np.unique(d.utc.to_numpy(),return_inverse=True)
    xyz=vec(d.ra,d.dec)
    for p in sorted((w/'names').glob('*')):
        if stop():break
        if not (p/'record.csv').exists():continue
        a=pd.read_csv(p/'known.csv',dtype={'code':str})
        b=pd.read_csv(p/'alerts.csv')
        s=pd.read_csv(p/'state.csv').iloc[0]
        f=fit(pd.concat([a,b],ignore_index=True),s)
        pred,cov,_=f.predict(t,'X05')
        sep=norm(xyz-vec(*pred.T)[k])*AS
        i=np.flatnonzero(sep<5.)
        u=d.iloc[i].assign(code='X05').copy()
        u['mjd']=u.utc
        u['gap']=sep[i]
        u['formal']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])[k[i]]
        u['seed']=u.measurement_id.isin(b.measurement_id)
        assert u.seed.sum()==len(b)
        u.to_csv(p/'near.csv',index=False)
        print(p.name,s.body,len(u),len(u)-len(b),u[~u.seed].gap.min(),flush=True)

def freeze():
    packet.mkdir(exist_ok=True)
    for p in sorted((w/'names').glob('*')):
        if not (p/'near.csv').exists():continue
        folder=packet/p.name
        folder.mkdir(exist_ok=True)
        for name in ('alerts.csv','known.csv','state.csv','near.csv'):
            shutil.copyfile(p/name,folder/name)
    # Input summary for the blind search. No non-detection or sky coverage inference.
    a=pd.read_csv(w/'fits.csv')
    r=pd.read_csv(w/'refits.csv')
    z=pd.read_csv(w/'tested.csv')
    print('free',len(a),a.eligible.sum(),'added nights',len(r),r.valid.sum(),flush=True)
    print('bounded',len(pd.read_csv(w/'bounds.csv')),'then gravity',len(z),z.valid.sum(),flush=True)
    for name in ('refits','tested'):
        d=pd.read_csv(w/(name+'.csv'))
        d.to_csv(packet/(name+'.csv.gz'),index=False)
    for name in ('bounds.csv','prior.csv'):
        shutil.copyfile(w/name,packet/name)
    a.to_csv(packet/'fits.csv.gz',index=False)

def replay(folder=packet):
    rows=[]
    alerts=set()
    for p in sorted(folder.iterdir()):
        if not p.is_dir() or not p.name.isdigit():continue
        record=check(p)
        b=pd.read_csv(p/'alerts.csv')
        a=pd.read_csv(p/'known.csv',dtype={'code':str})
        s=pd.read_csv(p/'state.csv').iloc[0]
        u=pd.read_csv(p/'near.csv')
        assert set(b.measurement_id)==set(u[u.seed].measurement_id)
        assert not alerts.intersection(b.measurement_id)
        alerts.update(b.measurement_id)
        f=fit(pd.concat([a,b],ignore_index=True),s)
        sep,sig=test(f,u)
        np.testing.assert_allclose(sep,u.gap,atol=.001)
        np.testing.assert_allclose(sig,u.formal,atol=.001)
        new=u[~u.seed&(u.gap<.6)&(abs(u.V-b.V.median())<1.3)].copy()
        if len(new):
            assert np.min(abs(new.utc.to_numpy()[:,None]-a.mjd.to_numpy()))>3./86400
            assert pd.concat([b,new]).utc.is_unique
        record['additional']=len(new)
        record['gap']=new.gap.max()
        rows.append(record)
    d=pd.DataFrame(rows)
    print(d[['name','old','new','additional','gap','span','original','held','rms','H','ok']].round(4).to_string(index=False))
    print('totals',d[['old','new','additional','ok']].sum().to_dict())
    print('tested third nights')
    for name in ['refits','tested']:
        s=pd.read_csv(folder/(name+'.csv.gz'))
        print(name,s.groupby('control').valid.agg(['size','sum']).to_dict())
    return d

if __name__=='__main__':
    import sys
    if '--more' in sys.argv:more()
    elif '--freeze' in sys.argv:freeze();replay().to_csv(packet/'results.csv',index=False)
    else:
        t=replay()
        a=pd.read_csv(packet/'results.csv')
        assert a.name.tolist()==t.name.tolist()
        np.testing.assert_allclose(t[['original','held','rms','r','e','q']],a[['original','held','rms','r','e','q']],atol=.001)
