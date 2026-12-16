"""Partition dense color samples by the first night's index to preserve every triple."""
from decam_colorsparse import *
def batches(d,center,w,fn,size=190):
    parts=[]
    n=np.zeros(6,dtype='i8')
    for k in range(0,len(d),size):
        if (ROOT/'halt').exists() or (work/'stop').exists() or (folder/'stop').exists():raise SystemExit
        mask=np.arange(len(d))//size==k//size
        try:h,t=pa.search(fn,d,mask,center,'W84',w,low=38.,high=950.,span=3060.,Hlim=5.15)
        except RuntimeError:
            if size<5:raise
            return batches(d,center,w,fn,size//2)
        n+=t
        if len(h):parts.append(h)
        if n[-1]>1450000:raise ValueError('aggregate in smaller sky regions')
    if parts:return pd.concat(parts,ignore_index=True),n
    return pd.DataFrame(),n
def process_dense(i,ex,folder=folder,region=None):
    w=folder/f'{i:03d}'
    r=plan().loc[i] if region is None else region
    b=pd.read_csv(w/'raw.csv.gz')
    if not (w/'positions.csv.gz').exists():
        x=select(b,ex)
        x['broad']=x.selected
        x['selected']=x.broad&(x.width<.55)&(x['flags']==0)&(x.bsemi>.68*x.asemi)&(x.fwhm/x.seeing).between(.67,1.46)
        x.to_csv(w/'positions.csv.gz',index=False)
    x=pd.read_csv(w/'positions.csv.gz')
    d=x[x.selected].reset_index(drop=True)
    print(i,len(b),len(x),sum(x.broad),len(d),flush=True)
    if len(d)>4400:raise ValueError('large search')
    if not (w/'stats.json').exists():
        center=(r.ra,r.dec)
        h,n=batches(d,center,w,pa.library(w))
        print('profiles',n.tolist(),flush=True)
        records=[]
        parts=[]
        counter=np.zeros(3,dtype='i8')
        fn=build(w)
        offset=0
        for j in range(0,len(h),16000):
            a=pa.translate(h.iloc[j:j+16000],d,center,'W84').reset_index(drop=True)
            if not len(a):continue
            a['l']=a.k
            a['V']=np.median(d.V.to_numpy()[a[pa.keys3].to_numpy(int)],axis=1)
            z,tests=match(fn,x,a,(*center,2.),w,window=2700.,station='W84',seeds=d)
            counter+=tests
            records.append(a)
            if len(z):
                z['dV']=abs(a.V.to_numpy()[z.trial]-x.V.to_numpy()[z.member])
                z=z[(z.sep<1.65)&(z.dV<1.1)].copy()
                z['trial']+=offset
                parts.append(z)
            offset+=len(a)
        hits=[0]*9
        if records:pd.concat(records,ignore_index=True).to_csv(w/'seeds.csv.gz',index=False)
        if parts:
            z=pd.concat(parts,ignore_index=True)
            z.to_csv(w/'hits.csv',index=False)
            hits=z.groupby('control').size().reindex(range(9),fill_value=0).to_list()
        stats=dict(field=i,raw=len(b),timed=len(x),selected=len(d),nights=d.night.nunique(),represented=int(d.ndet.sum()),
                   counts=n.tolist(),refined=offset,tests=counter.tolist(),hits=hits)
        print(stats,flush=True)
        (w/'stats.json').write_text(json.dumps(stats,default=int))
    if not (w/'four.json').exists():
        # For very dense fields use strict groups for the direct search.
        if sum(x.broad)>4700:x['broad']=x.selected
        direct(x,i,[(34,near(w)),(54,years.build(w))],region=r,dest=folder)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('ids',type=int,nargs='+')
    ex=all_visits()
    for i in p.parse_args().ids:process_dense(i,ex)
