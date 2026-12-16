"""Combine adjacent fields and find tracks using astrometry inside merged groups."""
from decam_colorrate import *
from pathlib import Path
def inputs(fields,ex):
    raw=[]
    anchors=[]
    obs=[]
    for i in fields:
        d=pd.read_csv(work/f'{i:03d}'/'positions.csv.gz')
        raw.append(d)
        z=load(i,ex)
        if z is None:continue
        d,a=z
        anchors.append(rates(d,a))
        obs.append(a)
    def order(data,col):
        return pd.concat(data,ignore_index=True).drop_duplicates(col).sort_values(['mjd',col]).reset_index(drop=True)
    return order(raw,'id'),order(anchors,'id'),order(obs,'measid')
def search(x,b,m,w):
    w.mkdir(exist_ok=True,parents=True)
    # Uncertainty in arcsec/hr = scatter/lever as used by the triple search.
    d=b[(b.smooth<6)&(b.loss<4.5)].copy().reset_index(drop=True)
    d['rms']=d.err*d.lever
    center=lonlat(unit(vec(x.ra,x.dec).mean(axis=0)))
    angle=max(AS*norm(vec(x.ra,x.dec)-vec(*center)))/3600.
    print('groups',len(x),'rates',len(b),'compatible',len(d),'angle',round(angle,2),flush=True)
    assert angle<8.
    d.to_csv(w/'rates.csv',index=False)
    if len(d)<3:return
    fn=pa.library(w)
    aa=[]
    count=np.zeros(6,dtype='i8')
    for j in range(0,len(d),130):
        own=(np.arange(len(d))//130==j//130)
        h,n=pa.search(fn,d,own,center,'W84',w,sigma=.10,low=32.,high=750.,span=3060.,Hlim=6.5,loss=19.)
        count+=n
        if len(h):aa.append(pa.translate(h,d,center,'W84'))
    print('profiles',count.tolist(),flush=True)
    if not aa:return
    a=pd.concat(aa,ignore_index=True)
    if not len(a):return
    ii=a[pa.keys3].to_numpy(int)
    a['l']=a.k
    a['V']=np.median(d.V.to_numpy()[ii],axis=1)
    a['power']=np.sum(d.sig.to_numpy()[ii]**2,axis=1)
    a['weak']=np.min(d.sig.to_numpy()[ii],axis=1)
    a['dV']=np.ptp(d.V.to_numpy()[ii],axis=1)
    a.to_csv(w/'seeds.csv.gz',index=False)
    z,tests=match(build(w),x,a,(*center,angle+.2),w,window=3200.,station='W84',seeds=d)
    print('refined',len(a),'min sig>2',sum(a.weak>2.),'prediction tests',tests.tolist(),flush=True)
    if len(z):
        z['dV']=abs(a.V.to_numpy()[z.trial]-x.V.to_numpy()[z.member])
        z=z[(z.sep<1.5)&(z.dV<1.05)].copy()
        print('hits',z.groupby('control').size().reindex(range(9),fill_value=0).to_list(),flush=True)
        z.to_csv(w/'hits.csv',index=False)
        extra=z[z.control==0].trial
    else:extra=[]
    use=a[((a.weak>2.)&(a.dV<.95))|((a.weak>1.35)&(a.power>65)&(a.loss<8))|a.index.isin(extra)].copy()
    print('selected',len(use),flush=True)
    if not len(use):return
    if len(use)>350:raise ValueError('large sample')
    rows=[]
    for j,p in use.iterrows():
        y=m[m.objectid.isin(p.ids.split())]
        f=Fit(y.mjd,'W84',y.ra,y.dec,y.sig,epoch=p.epoch,limits=(55300.,59200.)).solve(p[cols].to_numpy(float))
        el=elements(f.state)
        q=chi2.sf(f.chi2,2*len(y)-6)
        row=dict(trial=j,ids=p.ids,n=len(y),power=p.power,weak=p.weak,epoch=p.epoch,**dict(zip(cols,f.state)),rms=f.rms,p=q,
                 H=y.V.median()-10*np.log10(el['r']),**el)
        rows.append(row)
    v=pd.DataFrame(rows).sort_values(['p','power'],ascending=False)
    v.to_csv(w/'solutions.csv',index=False)
    print(v[['trial','ids','n','weak','rms','p','r','q','inc','H']].head(8).round(3).to_string(index=False),flush=True)
    return v
def run(fields):
    w=work/('union-'+'-'.join(map(str,fields)))
    return search(*inputs(fields,all_visits()),w)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('fields',type=int,nargs='+')
    run(p.parse_args().fields)
