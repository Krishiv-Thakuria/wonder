"""Find the independent W84 May arc using June motion before testing the middle exposure."""
from decam_ko15 import *
from decam_junemiddle import subtract_pair,estimate
from scipy.ndimage import maximum_filter
from scipy.spatial import cKDTree
from types import SimpleNamespace
seq=[453597,453606,453615]

def frame(r,where=home,catalog=storage):
    g=pd.read_csv(catalog/'gaia.csv')
    ps=pd.read_csv(catalog/'ps1.csv')
    with fits.open(where/f'ko-{r.expnum}.fits',memmap=False) as hd:
        assert hd[0].verify_checksum()==1 and hd[0].verify_datasum()==1
        h=hd[0].header
        assert h['EXPNUM']==r.expnum and h['RAWCHECK']=='0xffffffff'
        assert h['ARCHIVE']==r.md5sum and abs(h['MJD']-r.mid)<.0001 and h['BAND']==r.band
        a=hd[0].data.astype(float)
        w=wcs(h)
    v=np.isfinite(a)&(a!=0.)
    valid=minimum_filter(v.astype(int),size=33,mode='constant')>0
    bg,noise=robust(a[v])
    im=np.where(v,a-bg,0.)
    sigma=h['FWHM']/2.355
    origin,gaia,delta,sigma=align(g,r,im,valid,w,sigma,noise)
    img,s=field(im,sigma,valid)
    zp,scatter,stars=calibrate(ps,w,delta,origin,SimpleNamespace(band='r'),valid,img,s)
    print(r.expnum,'gaia',len(gaia),delta.round(3),'sigma',round(sigma,2),'stars',len(stars),
          'zp r proxy',round(zp,3),round(scatter,3),'5s',round(zp-2.5*np.log10(5*s),2),flush=True)
    h['FWHM']=sigma*2.355*.263
    return SimpleNamespace(a=im,raw=(im,w,h,v),w=w,origin=origin,delta=delta,sigma=sigma,
                           zp=zp,img=img,valid=valid,s=s,
                           pixel=lambda sky:w.all_world2pix(unproject(project(sky,origin)+delta,origin),0,quiet=True),
                           world=lambda xy:unproject(project(w.all_pix2world(xy,0),origin)-delta,origin))

def ensemble():
    x,s=constraints()
    d,u=point(s)
    loc=d.index.get_indexer(seq)
    sky=np.stack(lonlat(u[:,loc].reshape(-1,3)),axis=1).reshape(-1,3,2)
    origin=d.loc[seq[1],['pra','pdec']].to_numpy(float)
    xy=project(sky.reshape(-1,2),origin).reshape(-1,3,2)
    return d,origin,xy

def values(f,sky):
    x,y=f.pixel(sky).T
    flux=at(f.img,x,y)
    flux[at(f.valid.astype(float),x,y)<.99]=np.nan
    return flux/f.s,f.zp-2.5*np.log10(np.where(flux>0,flux,np.nan))

def locate(where=home,catalog=storage):
    d,origin,xy=ensemble()
    a,b=[frame(d.loc[n],where,catalog) for n in seq[::2]]
    diff,valid,param=subtract_pair(a.raw,b.raw)
    first=a.pixel(unproject(xy[:,0],origin))
    last=a.pixel(unproject(xy[:,2],origin))
    step=np.median(last-first,axis=0)
    print('first to last',step.round(3),'range',np.ptp(last-first,axis=0).round(3))
    y,x=np.indices(diff.shape)
    u,v=x+step[0],y+step[1]
    neg=-at(diff,u,v)
    # Compare both polarities. A single bright spike with no companion is insufficient.
    good=valid&(at(valid.astype(float),u,v)>.99)
    def score(p,n):return np.where(good,(.25*(p+n)+.5*np.minimum(p,n)),-1.e10)
    score1=score(diff,neg)
    score2=score(-diff,-neg)
    family=cKDTree(first)
    rows=[]
    for sign,img in [(1,score1),(-1,score2)]:
        yy,xx=np.where((img==maximum_filter(img,size=9))&(img>2.))
        if not len(yy):continue
        stars=np.c_[xx,yy]
        sep,k=family.query(stars)
        s=np.stack([a.world(stars),a.world(stars+step)],axis=1)
        za,ma=values(a,s[:,0]);zb,mb=values(b,s[:,1])
        z=pd.DataFrame(dict(sign=sign,x=xx,y=yy,response=img[yy,xx],first=sign*diff[yy,xx],last=sign*neg[yy,xx],
             gap=sep*.263,sn1=za,sn2=zb,r1=ma,r2=mb,ra=s[:,0,0],dec=s[:,0,1]))
        rows.append(z.sort_values('response',ascending=False))
    out=pd.concat(rows,ignore_index=True)
    print('tested',good.sum(),'path extrema',out.groupby('sign').size().to_dict())
    print(out.groupby('sign',sort=False).head(8).round(3).to_string(index=False))
    return out,diff,step,a,b,d

def centers(rows,diff,step,a,b,d):
    out=[]
    for row in rows.itertuples():
        cen=np.array([row.x,row.y])
        try:
            p=estimate(diff,cen,step)
            q=estimate(-diff,cen+step,-step)
        except (ValueError,AssertionError):
            print('seed',cen,'failed centroid',flush=True)
            continue
        px=np.array([[p['x'],p['y']],[q['x'],q['y']]])
        sky=a.world(px)
        print('seed',cen,'separation residual px',np.round(px[1]-px[0]-step,2),
              'signals',round(p['signal'],2),round(q['signal'],2),'width',round(p['width'],2),round(q['width'],2))
        z=d.loc[seq[::2],['expnum','mid']].copy()
        z['ra'],z['dec']=sky.T
        z['seed']=row.Index
        z['sig']=.25
        z['V']=[values(f,k[None])[1][0]+.30 for f,k in zip([a,b],sky)]
        out.append(z.rename(columns={'mid':'mjd'}))
    return pd.concat(out,ignore_index=True) if out else pd.DataFrame()

def screen(where=home,catalog=storage):
    rows,*aux=locate(where,catalog)
    select=rows[(rows.sign==1)&(rows.gap<24.)].head(8)
    print('near',len(select))
    if not len(select):return rows,None,None
    z=centers(select,*aux)
    if not len(z):return rows,None,None
    raw=pd.read_csv(root/'published.csv')
    raw=raw[raw.site=='W84'].copy()
    raw['sig']=.37
    raw['V']=raw.mag+.3
    fits=[]
    for seed,points in z.groupby('seed'):
        x=pd.concat([raw,points],ignore_index=True)
        s=profile(x,nr=1401,nv=57,bounds=(30.,85.))
        if not len(s):continue
        k=s.nsmallest(1,'chi').copy()
        g=s[s.delta<12.]
        k['seed']=seed
        k['rlo']=g.r.min();k['rhi']=g.r.max()
        k['q']=elements(k[statecols].to_numpy()[0])['q']
        fits.append(k)
    if not len(fits):return rows,z,None
    tests=pd.concat(fits,ignore_index=True)
    print(tests[['seed','chi','r','q','rlo','rhi','H']].round(3).to_string(index=False))
    return rows,z,tests
if __name__=='__main__':
    for name,a in zip(['peaks','points','fits'],screen()):
        if a is not None:a.to_csv(storage/f'{name}.csv',index=False)
