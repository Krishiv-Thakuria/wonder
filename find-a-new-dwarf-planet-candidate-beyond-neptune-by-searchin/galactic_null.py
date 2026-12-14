"""Measure accidental matches for the relaxed three-season search.

Displace every proposed fifth position on the local tangent plane using
one fixed offset per control. Restore its relative residual at the true
prediction, then solve the gravitational orbit for all five positions.
"""
import argparse,time,json
from pathlib import Path
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from galactic_fields import fields,base,exposures
from galactic_wider import pilot
from middle_pair import prepare,orbit,predict,negative,ROOT
from sky import AS,norm,vec,basis,observer,tdb,unit,lonlat
from orbit import Fit

folder=base/'relaxed'
target=folder/'offsets'
shifts=np.array([[0,0]]+[[x,y] for x in range(-2,3) for y in range(-2,3) if x or y])*22.


def search(tile,center,exp):
    key=f'{tile:03d}'
    src=folder/(key+'-paths.csv.gz')
    stats=json.loads((folder/(key+'.json')).read_text())
    if stats['refined']==0:return []
    d=pd.read_csv(folder/(key+'-sources.csv.gz'))
    q=prepare(pd.read_csv(base/(key+'.csv.gz')),exp,wide=True)
    s=pd.read_csv(src)
    use=s[(s.rms2<.30)&(s.r>50)]
    assert len(use)==stats['refined']
    t,idx=np.unique(q.mjd.values,return_inverse=True)
    o=observer(t,'W84')
    xyz=vec(q.ra,q.dec)
    tree=cKDTree(np.column_stack([xyz*AS,idx*9.]))
    tested=0
    matches=[]
    for k in range(0,len(use),48):
        a=use.iloc[k:k+48]
        st,epoch,err=orbit(d,a,center)
        pos=predict(st,tdb(t)[None,:]-epoch[:,None],o[None,:,:])[0]
        indices=a[['i','j','k','l']].to_numpy()
        ts=d.mjd.values[indices]
        valid=np.min(abs(t[None,:,None]-ts[:,None,:]),axis=2)>.50
        i,j=np.where(valid)
        tested+=len(i)
        if not len(i):continue
        original=pos[i,j]
        frame=basis(original)[:,:2,:]
        for h,step in enumerate(shifts):
            delta=np.einsum('i,nij->nj',step,frame)
            pred=unit(original+delta/AS)
            hits=tree.query_ball_point(np.column_stack([pred*AS,j*9.]),2.5,return_sorted=False)
            for m,ids in enumerate(hits):
                if not ids:continue
                trial=i[m]
                z=d.iloc[indices[trial]]
                for l in ids:
                    if abs(q.V.iloc[l]-z.V.median())>1.35:continue
                    # Translate the observed displacement vector back to
                    # the undisplaced sky position. Tiny curvature terms
                    # are negligible for offsets under 63 arcsec.
                    point=unit(xyz[l]-delta[m]/AS)
                    ra,dec=lonlat(point)
                    sky=np.r_[z.ra.values,ra],np.r_[z.dec.values,dec]
                    times=np.r_[z.mjd.values,t[j[m]]]
                    record=dict(field=tile,seed=int(a.index[trial]),control=h,dx=step[0],dy=step[1],
                                id=q.id.iloc[l],sep=norm(xyz[l]-pred[m])*AS,passed=False)
                    try:
                        f=Fit(times,'W84',*sky,.20,epoch=epoch[trial]).solve(st[trial])
                        bound=bool(negative(f.state[None])[0])
                        record.update(rms=f.rms,bound=bound,passed=bool(bound and f.rms<.25))
                    except (ValueError,np.linalg.LinAlgError) as exc:record.update(error=type(exc).__name__)
                    matches.append(record)
    assert tested==stats['tested']
    assert sum(r['control']==0 for r in matches)==stats['extras']
    assert sum(r['control']==0 and r['passed'] for r in matches)==stats['passed']
    return matches


def report(w):
    counts=w.groupby('control').passed.agg(['size','sum']).reindex(np.arange(len(shifts)),fill_value=0)
    print(counts.T.to_string())
    print('center',counts.iloc[0].to_dict(),'control mean',counts.iloc[1:].mean().to_dict())
    print('controls >= observed number of passing fits',sum(counts.iloc[1:]['sum']>=counts.iloc[0]['sum']))
    for k in ['rms','sep']:
        a=w[w.passed].groupby('control')[k].min().reindex(np.arange(len(shifts)))
        print(k,'center',a.iloc[0],'controls <= it',sum(a.iloc[1:]<=a.iloc[0]))
    print('passing fits')
    print(w[w.passed].sort_values('rms').head(10).round(4).to_string(index=False))


def run():
    target.mkdir(exist_ok=True)
    exp=exposures().sort_values('mjd').reset_index(drop=True)
    table=fields().set_index('tile')
    rows=[]
    for i in pilot:
        if (ROOT/'halt').exists():return
        t=time.monotonic()
        p=target/f'{i:03d}.json'
        if not p.exists():
            r=table.loc[i]
            items=search(i,(r.ra,r.dec),exp)
            p.write_text(json.dumps(items))
        data=json.loads(p.read_text())
        rows+=data
        print('field',i,'matches',len(data),'passed',sum(r['passed'] for r in data),
              'seconds',round(time.monotonic()-t,2),flush=True)
    w=pd.DataFrame(rows)
    w.to_csv(folder/'null.csv',index=False)
    report(w)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--frozen',action='store_true')
    if p.parse_args().frozen:report(pd.read_csv('measurements/plane-null.csv'))
    else:run()
