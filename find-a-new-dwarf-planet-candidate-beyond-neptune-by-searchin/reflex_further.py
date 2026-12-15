"""Predict an extra night among adjacent NSC tiles and unused data in the original cone."""
from reflex_plan import *
from four_mosaic import pointings,collect
from ztf_extra import offsets
from sky import basis,unit
def all_points(k,ex):
    p,a=tables()
    loc=p.loc[k]
    sky=vec(loc.ra,loc.dec)
    data=[]
    for i,x in p.iterrows():
        if not (dest/f'{i:02d}.json').exists():continue
        if norm(vec(x.ra,x.dec)-sky)*AS>5*3600:continue
        v=frame(i,ex)
        v['field']='ANU-'+str(i)
        data.append(v)
    for tag,filename,field in pointings():
        if norm(vec(*field[:2])-sky)*AS>4.7*3600:continue
        v=collect([(tag,filename,field)],ex)
        data.append(v)
    cols=['id','ra','dec','mjd','V','expnum','field','filter','flags']
    return pd.concat([t[cols] for t in data],ignore_index=True).drop_duplicates('id').sort_values('mjd').reset_index(drop=True)
def check(k,ex):
    w=dest/f'{k:02d}'
    fits=pd.read_csv(w/'fits.csv')
    b=pd.read_csv(w/'positions.csv')
    d=all_points(k,ex)
    print(k,'sources',d.field.value_counts().to_dict(),flush=True)
    visits,ix=np.unique(d.mjd.to_numpy(),return_inverse=True)
    orig=vec(d.ra,d.dec)
    tree=cKDTree(orig)
    matches=[]
    total=0
    for j,r in fits.iterrows():
        if (ROOT/'halt').exists() or (dest/'stop').exists():return
        y=b[b.trial==r.trial].sort_values('mjd')
        f=solve(y,r)
        gap=np.min(abs(visits[:,None]-y.mjd.values),axis=1)
        rd,c,_=f.predict(visits,'W84')
        sig=np.sqrt(np.linalg.eigvalsh(c)[:,1])
        pred=vec(*rd.T)
        total+=int(sum(gap>.55))
        near=tree.query_ball_point(pred,21./AS)
        for i,idx in enumerate(near):
            if gap[i]<.55 or not len(idx):continue
            for m in idx:
                if ix[m]!=i:continue
                dx=AS*basis(pred[i])[:2]@(orig[m]-pred[i])
                v=norm(dx-offsets)
                t=v.argmin()
                if v[t]>3:continue
                dv=abs(y.V.median()-d.V.iat[m])
                z=np.sqrt(dx@np.linalg.inv(c[i]+np.eye(2)*.21**2)@dx)
                q=dict(trial=r.trial,control=t,sep=v[t],z=z,sigma=sig[i],dt=gap[i],dv=dv,**d.iloc[m].to_dict())
                matches.append(q)
                if t==0:print('arrival',k,r.trial,q['field'],q['id'],'days sep z dv',np.round([gap[i],v[t],z,dv],3),flush=True)
    a=pd.DataFrame(matches)
    if len(a):
        a.to_csv(w/'further.csv',index=False)
        a=a[(a.dv<1.1)&(a.sep<1.5)]
        n=a.groupby('control').size().reindex(range(9),fill_value=0).to_list()
    else:n=[0]*9
    print('further',k,len(fits),len(visits),total,n,flush=True)
    (w/'further.json').write_text(json.dumps(dict(field=k,rows=len(d),exposures=len(visits),pred=total,hits=n)))
def run(minutes):
    end=time.monotonic()+minutes*60.
    e=all_visits()
    while True:
        p,_=tables()
        for f in sorted(dest.glob('??/stats.json')):
            if (ROOT/'halt').exists() or (dest/'stop').exists():return
            k=int(f.parent.name)
            if (f.parent/'further.json').exists() or not (f.parent/'fits.csv').exists():continue
            other=p.index[p.i==p.loc[k].i]
            if not all((dest/f'{j:02d}.json').exists() for j in other):continue
            check(k,e)
        if time.monotonic()>end:return
        time.sleep(76)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=int,default=0)
    run(p.parse_args().minutes)
