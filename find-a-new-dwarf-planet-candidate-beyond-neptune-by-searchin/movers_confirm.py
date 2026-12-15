"""Fit entire fourth visits to Sloan triples and measure in-sample recovery."""
from movers_links import *
from dad_four import augment,matrices,Rapid,elements,seasons
from known import Catalog


def load(tag):
    w=folder/tag
    m=pd.read_csv(w/'input.csv.gz',dtype={'objID':str,'Name':str,'code':str,'archive':str})
    m['name']=m.Name.fillna('')
    a=pd.read_csv(w/'triple.csv.gz')
    return w,m,a


def controls():
    w,m,a=load('controls')
    hits=0
    truth=m.name.to_numpy(dtype=str)
    idx=a[['i','j','k']].values
    controls={}
    seen=set()
    for d in pd.read_csv(w/'local.csv',chunksize=70000):
        u=idx[d.seed]
        v=truth[d.row]
        mask=(v!='')&np.all(truth[u]==v[:,None],axis=1)
        hits+=int(mask.sum())
        seen.update(v[mask])
        for j,name in enumerate(np.unique(v[mask])):
            keep=np.flatnonzero(mask&(v==name))
            k=keep[np.argmin(d.sep.values[keep])]
            r=d.iloc[k]
            if name not in controls or r.sep<controls[name][0]:
                controls[name]=r.sep,int(r.seed),int(r.row)
    print('same-object fourth detections',hits,'bodies',len(seen),flush=True)
    result=pd.DataFrame([(n,*controls[n]) for n in sorted(controls)],columns=['object','sep','seed','row'])
    result.to_csv(w/'confirmed.csv',index=False)
    print(result.sort_values('sep').head(8).to_string(index=False))


def run(itf):
    w,m,a=load('blind')
    key='itf' if itf else 'local'
    h=pd.read_csv(w/(key+'.csv')).sort_values('sep')
    print(key,'matches',len(h),flush=True)
    if not len(h):return
    m=m[['id','mjd','ra','dec','code','mag','name']]
    if itf:
        m,more=augment(rows(),m,h.row.unique())
        loc=dict(zip(m.id,m.index))
        groups={k:tuple(loc['I'+str(x)] for x in v) for k,v in more.items()}
    else:groups={k:(k,) for k in h.row}
    t=m.mjd.values
    mat,wt=matrices(m)
    fast=Rapid(10.,'sdss'+key)
    cat=Catalog()
    seen=set()
    fits=[]
    packets=[]
    for r in h.itertuples():
        x=a.iloc[r.seed]
        ids=groups[r.row]
        if not ids:continue
        base=[int(x[k]) for k in ('i','j','k')]
        j=base+list(ids)
        z=tuple(sorted(j))
        if z in seen:continue
        seen.add(z)
        state=x[cols].values.astype(float)
        try:
            pred=norm(fast.evaluate(state,x.epoch,mat[j][3:])[:,:,0])
            st,err=fast.fit(state,x.epoch,mat[j],len(j),wt[j])
            e=elements(st)
        except (ValueError,np.linalg.LinAlgError):continue
        rms=np.mean(err**2)**.5
        p=m.iloc[j]
        v=m.iloc[base].mag.median()
        first=p.iloc[0]
        count=len(np.unique(seasons(t[j],first.ra)))
        item=dict(seed=r.seed,extra=r.row,name=p.iloc[-1]['name'],station=p.iloc[-1].code,n=len(j),
            span=np.ptp(t[j]),seasons=count,rms=rms,worst=err.max(),sep=r.sep,held=pred.max(),V=v,
            H=v-10*np.log10(e['r']),epoch=x.epoch,**e,**dict(zip(cols,st)))
        ok=(rms<.50 and err.max()<1.4 and e['a']>0 and e['q']>8 and e['r']>29)
        item['ok']=ok
        if ok:
            item['near'],item['dist']=cat.near(first.mjd,first.code,first.ra,first.dec,1)[0]
            packets.append(p.assign(seed=r.seed,extra=r.row,source=key,res=err))
        fits.append(item)
    print('unique',len(seen),'converged',len(fits),flush=True)
    if not fits:return
    z=pd.DataFrame(fits)
    z.to_csv(w/(key+'-tested.csv'),index=False)
    if packets:
        pd.concat(packets,ignore_index=True).to_csv(w/(key+'-packets.csv'),index=False)
    print('passes',sum(z.ok),'at least 3 seasons',sum(z.ok&(z.seasons>=3)),flush=True)
    print(z.sort_values('rms').head(16)[[k for k in ['seed','extra','n','name','station','seasons','span','r','q','H','rms','held','ok','near','dist'] if k in z]].round(3).to_string(index=False),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--controls',action='store_true')
    p.add_argument('--itf',action='store_true')
    a=p.parse_args()
    if a.controls:controls()
    else:run(a.itf)
