"""Search one long NSC entry at a time, including stares with dozens of exposures."""
from decam_fragments import store,schedule,all_visits
from decam_angularrate import *
from canfind_validate import rate
from decam_colortest import timed
from decam_colorid import measure
from decam_colorcheck import screen as prior
from known import Catalog
area=ROOT/'long-stares'
def sql(t,r):
    cols=','.join(k+h for k in bands for h in ('mag','err','rms'))
    return ('select id,ra,dec,mjd,pmra,pmdec,pmraerr,pmdecerr,raerr,decerr,deltamjd,ndet,nphot,flags,asemi,bsemi,fwhm,class_star,'+cols+
        f' from nsc_dr2.object where q3c_radial_query(ra,dec,{t.ra:.8f},{t.dec:.8f},{r:.6f}) '
        f'and mjd between {t.night+.6} and {t.night+1.6} and deltamjd between .025 and .475 '
        'and ndet between 4 and 240 and nphot>=4 and flags<=7 and fwhm between .4 and 2.65 and bsemi>.42*asemi '
        'and pmra between -47000000 and 47000000 and pmdec between -47000000 and 47000000 '
        'and pmraerr between 1 and 18000000 and pmdecerr between 1 and 18000000 '
        'and least(gmag,rmag,imag,zmag,vrmag) between 15.8 and 24.5 limit 29500')
def select(w,i):
    z=pd.read_csv(w/'raw.csv.gz')
    if not len(z):return
    d=rates(z)
    d['motion']=d.span*np.hypot(d.vx,d.vy)
    g=d[(d.sig>3.1)&(d.motion>.63)&(d.loss<2.8)&(d.spread<1.25)&(d.V<24.65)].copy()
    # Compare with motion in the opposite direction at the same times and locations.
    rev=d[(d.sig>3.1)&(d.motion>.63)&(d.spread<1.25)&(d.V<24.65)].copy()
    reverse=0
    if len(rev):
        rev['vx']=-rev.vx
        rev['vy']=-rev.vy
        reverse=sum(screen(rev).loss<2.8)
    old=store/str(i)/'measure.csv.gz'
    seen=set(pd.read_csv(old).objectid) if old.exists() else set()
    used=g.id.isin(seen)
    q=g[~used].copy()
    q['rank']=np.minimum(q.sig,24)+1.25*np.log(q.ndet)+np.minimum(3.,q.span)+3.*(q.hmin<5.8)+1.*(q.V-10*np.log10(q.lo)<6.)-.5*q.spread
    q=q.sort_values('rank',ascending=False)
    print('stare',i,'entries',len(z),'long',sum(z.ndet>44),'plausible',len(g),'reversed',reverse,'already tested',sum(used),'new',len(q),'bright',sum(q.hmin<5.8),flush=True)
    if not len(q):return
    return q[q.ndet.cumsum()<=2600].head(132)
def verify(w,ex,c):
    a=pd.read_csv(w/'selected.csv').set_index('id')
    z=pd.read_csv(w/'measure.csv.gz')
    m=timed(z[z.exposure.isin(ex.exposure)],ex)
    idx=ex.set_index('exposure')
    rec=[]
    for name,x in m.groupby('objectid'):
        if name not in a.index or len(x)!=a.loc[name].ndet or not x.expnum.is_unique:continue
        r=rate(x,idx)
        if r is None:continue
        u=x.fwhm/idx.loc[x.exposure,'fwhm'].to_numpy()
        rec.append(dict(id=name,psf=u.between(.52,1.68).mean(),**r))
    if not rec:return
    b=pd.DataFrame(rec)
    b.to_csv(w/'allrates.csv',index=False)
    h=b[(b.rate_loss<2.8)&(b.sig>3.5)&(b.smooth<3.5)&(b.psf>.65)&(b.spread<1.55)].copy()
    print('individual rates',len(b),'retained',len(h),flush=True)
    if not len(h):return
    t=prior(m,set(h.id),c)
    q=h.merge(t,on='id')
    q.to_csv(w/'checked.csv',index=False)
    print(q[['id','n','span','sig','smooth','psf','V','lo','hi','hmin','hmax','name','worst']].round(3).head(18).to_string(index=False),flush=True)
    return q
def search(ids):
    ex=all_visits()
    d=schedule(ex)
    c=Catalog()
    failed=0
    for i in ids:
        if (ROOT/'halt').exists() or (area/'stop').exists():return
        w=area/str(i)
        w.mkdir(parents=True,exist_ok=True)
        if (w/'complete').exists():continue
        if sum(f.stat().st_size for f in area.glob('*/raw.csv.gz'))>62000000:return
        f=w/'raw.csv.gz'
        if not f.exists():
            t=d.iloc[i]
            print('request',i,round(t.ra,3),round(t.dec,3),flush=True)
            try:
                raw=nsc(sql(t,.98),timeout=200)
                if not raw.startswith(b'id,ra,dec') or raw.count(b'\n')>=29500:raise ValueError(raw[:88])
                write(f,raw)
                failed=0
            except (ValueError,requests.RequestException) as err:
                print('unavailable',i,str(err)[:95],flush=True)
                failed+=1
                if failed>=3 or getattr(getattr(err,'response',None),'status_code',None) in (401,403,429):return
                time.sleep(160)
                continue
        q=select(w,i)
        if q is not None and len(q):
            q.to_csv(w/'selected.csv',index=False)
            if not (w/'measure.csv.gz').exists():time.sleep(86)
            if (ROOT/'halt').exists() or (area/'stop').exists():return
            m=measure(q,w)
            if m is None:return
            verify(w,ex,c)
        (w/'complete').touch()
        time.sleep(110)
if __name__=='__main__':
    priority=[9,5,11,6,4,12,2,16,13,0,3,14,8,1,10,7,15]
    search(priority+[i for i in range(17,69)])
