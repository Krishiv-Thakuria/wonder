"""Nominate curved paths using only training blocks. Test against separate science frames."""
from tess_blind import *
from tess_site import trajectory
from scipy.interpolate import CubicSpline
from contextlib import redirect_stdout
from pathlib import Path
import json,sys

fields=[(113.31360,-7.02234),(110.12510,-5.32456),(115.74051,-11.38014),(112.28519,-.82481),(108.7071,-.44184),(116.92542,-7.32081)]
place=base/'blocks'
def read(field):
    if field<0:return source('Sedna')
    a,d=fields[field]
    raw=cut(a,d,7,92,86)
    sha=hashlib.sha256(raw).hexdigest()
    with fits.open(io.BytesIO(raw),memmap=False) as hd:
        assert hd[0].header['SECTOR']==7
        h=hd[1].header
        w=frame(h)
        z=hd[1].data
        t=z['TIME']+h['BJDREFI']+h['BJDREFF']-2400000.5-np.nan_to_num(z['TIMECORR'])
        keep=np.isfinite(t)&(z['QUALITY']==0)
        data=np.asarray(z['FLUX'][keep],dtype='f4')
        print('frame',a,d,len(data),h['1CRV5P'],h['2CRV5P'],sha,flush=True)
        if np.mean(np.isfinite(data))<.95:raise ValueError('edge')
    return t[keep],data,w,sha

def reduce(t,raw):
    t,image,wt,ref=clean(t,raw,10)
    return bins(t,*smooth(image,wt),interval=.235)

def product_for(field,repeat=False):
    folder=place/str(field)
    folder.mkdir(exist_ok=True,parents=True)
    f=folder/'split.npz'
    if not f.exists() or repeat:
        t,raw,w,sha=read(field)
        # Use one full block in every three, separated across the month.
        validation=(np.floor((t-t.min())/.83).astype(int)%3==1)
        assert len(t)>500 and .22<np.mean(validation)<.46
        pack=dict(sha=sha,header=w.to_header().tostring())
        for a,subset in zip(['a','b'],[~validation,validation]):
            u,h,v,n=reduce(t[subset],raw[subset])
            pack[a+'t']=u
            pack[a+'h']=h.astype('f4')
            pack[a+'v']=v.astype('f4')
            pack[a+'n']=n
        q=f.with_suffix('.part')
        with q.open('wb') as fp:np.savez_compressed(fp,**pack)
        with np.load(q) as d:
            for k,val in pack.items():np.testing.assert_array_equal(val,d[k])
        q.replace(f)
    with np.load(f) as d:
        w=WCS(fits.Header.fromstring(d['header'].item()))
        splits=[tuple(d[part+k] for k in 'thvn') for part in 'ab']
        return folder,splits,w,d['sha'].item()

def assess(field,step=1.,repeat=False):
    folder,((t,h,v,n),(u,l,m,o)),w,sha=product_for(field,repeat)
    g=trajectory('Sedna' if field<0 else '2022 TW58')
    assert np.all(np.isfinite(g(np.r_[t,u])))
    # Peak selection has no access to the validation stack.
    a,paths=search(t,h,v,w,step,g)
    if a.empty:raise ValueError('no peaks above threshold')
    a.to_csv(folder/'selected.csv',index=False)
    records=[]
    for p in a.itertuples():
        if paused():raise SystemExit
        track=p.direction*paths[p.index]+[p.x,p.y]
        test=CubicSpline(t,track,axis=0)(u)
        try:reply=measure(u,l,m,test)
        except ValueError:continue
        start,mid,end=w.all_pix2world(track[[0,len(t)//2,-1]],0)
        rows=dict(field=field,sign=p.direction,rank=p.rank,x=p.x,y=p.y,dx=p.dx,dy=p.dy,
            train=p.score,validation=reply['total'],exceed=reply['exceed'],controls=reply['controls'],
            min5=min(reply[f'seg{i}'] for i in range(5)),positive=sum(reply[f'seg{i}']>0 for i in range(5)),
            flux=reply['flux'],relative=reply['fraction'],t0=t[0],ra0=start[0],dec0=start[1],
            tm=t[len(t)//2],ram=mid[0],decm=mid[1],t1=t[-1],ra1=end[0],dec1=end[1],
            nt=sum(n),nv=sum(o),range_grid=p.r,trials=p.tested,templates=p.paths,sha=sha)
        if field<0:
            true=w.all_world2pix(np.column_stack(lonlat(geocentric('Sedna',u)-g(u))),0)
            rows['validation_rms']=np.sqrt(np.mean(norm(test-true)**2))
        records.append(rows)
    b=pd.DataFrame(records)
    b.to_csv(folder/'validation.csv',index=False)
    print('tested',field,len(b),'train frames',sum(n),'held out',sum(o),flush=True)
    print(b.groupby('sign').head(3).iloc[:,:15].round(3).to_string(index=False))
    print('strongest validation',b.nlargest(2,'validation').iloc[:,:15].round(3).to_string(index=False))
    if field<0:print('Sedna rms',b[(b.sign==1)&(b['rank']==0)].validation_rms.item())
    return b

if __name__=='__main__':
    for arg in sys.argv[1:]:
        if paused():break
        assess(int(arg))
