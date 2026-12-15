"""Fit two DECam visits plus the Rubin anchor, then predict independent exposures."""
from reflex_anu import *
from survey_match import coordinates
from parallax3 import ct,subprocess,initial,refine,rates
from ztf_extra import build,match,cols
from ztf_tracks import coords
from season_fifth import negative
from orbit import Fit
from sky import elements
def compiler():
    so=dest/'old.so'
    subprocess.run(['c++','-O3','-std=c++17','-shared','-fPIC','reflex_older.cpp','-o',so],check=True)
    f=ct.CDLL(str(so.resolve())).older
    f.argtypes=[ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_char_p,ct.c_void_p]+[ct.c_double]*4
    f.restype=ct.c_int
    return f,build(dest)
def process(k,w,x,b,d,center,lib,tile=None):
    # The recent observation is always index zero. Use just the DECam
    # observations, sorted by time, for corroborating nights.
    r=pd.DataFrame([x])
    r['V']=r.mag
    u=coords(r,center,station='X05')
    slope=rates(r,center,'X05',max(.085,x.err*x.lever))
    obs=np.ascontiguousarray(np.vstack([u,coordinates(d,center)]),dtype='f8')
    counts=np.zeros(5,dtype='i8')
    tmp=w/'older.part'
    lo=max(x.rmin-5,29.,10**((x.mag-6.6)/10))
    hi=min(x.rmax+10,550.)
    try:
        status=lib[0](obs.ctypes.data,len(obs),slope.ctypes.data,str(tmp).encode(),counts.ctypes.data,1./hi,1./lo,4*max(x.err,.085/x.lever),1.15)
        if status:raise RuntimeError((status,counts))
        q=pd.read_csv(tmp)
    finally:tmp.unlink(missing_ok=True)
    print('tile',k,'tests',counts,'distance',round(lo,1),round(hi,1),flush=True)
    info=dict(field=k,rows=len(d),counts=counts.tolist(),solutions=0)
    if not len(q):return info
    allrows=pd.concat([r[['ra','dec','mjd','V']],d[['ra','dec','mjd','V']]],ignore_index=True)
    v=vec(allrows.ra,allrows.dec)
    t=tdb(allrows.mjd.to_numpy())
    stamps,ix=np.unique(d.mjd.to_numpy(),return_inverse=True)
    o=np.vstack([observer(np.array([x.mjd]),'X05'),observer(stamps,'W84')[ix]])
    kept=[]
    for offset in range(0,len(q),3000):
        a=q.iloc[offset:offset+3000].copy()
        idx=a[['i','j','k']].to_numpy()
        init,epoch=initial(a,idx,center,v,o,t)
        states,err=refine(init,t[idx]-epoch[:,None],o[idx],v[idx])
        keep=(err<.36)&negative(states)&(norm(states[:,:3])>lo-3.)
        y=a[keep].copy()
        y['epoch']=epoch[keep]
        y['r0']=norm(states[keep,:3])
        y['err']=err[keep]
        y[cols]=states[keep]
        kept.append(y)
    a=pd.concat(kept,ignore_index=True)
    info['refined']=len(a)
    if not len(a):return info
    a['l']=a.k
    if tile is None:tile=tables()[0].loc[k]
    h,m=match(lib[1],d,a,(tile.ra,tile.dec,1.35),w,window=6200.,station='W84',seeds=allrows)
    info['predictions']=m.tolist()
    if not len(h):return info
    h=h[h.sep<1.5]
    info['hits']=h.groupby('control').size().reindex(range(9),fill_value=0).to_list()
    print('seeds',len(a),'forecasts',m.tolist(),'hits',info['hits'],flush=True)
    u=h[h.control==0]
    if not len(u):return info
    g=u.groupby('trial').size().sort_values(ascending=False)
    a.iloc[g.index].to_csv(w/'seeds.csv',index_label='trial')
    u.to_csv(w/'hits.csv',index=False)
    rows=[];fits=[]
    seen=set()
    for j in g.index:
        if (ROOT/'halt').exists() or (dest/'stop').exists():return
        s=a.loc[j]
        idx=[int(s.j)-1,int(s.k)-1]+list(u[u.trial==j].member)
        key=tuple(sorted(idx))
        if key in seen:continue
        seen.add(key)
        old=d.iloc[idx].copy()
        old['code']='W84'
        recent=b.rename(columns={'mjd':'tai','utc':'mjd'}).assign(code='X05',id=b.measurement_id.astype(str))
        y=pd.concat([old,recent],ignore_index=True).sort_values('mjd')
        y=y[['id','mjd','ra','dec','code','V']]
        rows.append(y.assign(trial=j))
        sig=np.where(y.code=='X05',.105,.17)
        try:
            f=Fit(y.mjd,y.code.to_numpy(),y.ra,y.dec,sig,epoch=s.epoch).solve(s[cols].to_numpy(float))
            if f.rms>.34:continue
            e=elements(f.state)
            if e['a']<=0:continue
            rd=f.predict(stamps,'W84')[0]
            delta=AS*norm(vec(*rd.T)[ix]-v[1:])
            z=d[delta<1.0]
            H=y.V.median()-10*np.log10(e['r'])
            print('fit',k,j,len(y),'arc',np.ptp(y.mjd),'r H RMS',e['r'],H,f.rms,'groups',z.mjd.astype(int).nunique(),flush=True)
            fits.append(dict(trial=j,n=len(y),rms=f.rms,H=H,days=np.ptp(y.mjd),epochs=z.mjd.astype(int).nunique(),epoch=f.epoch,**e,**dict(zip(cols,f.state))))
        except (ValueError,np.linalg.LinAlgError):continue
    if rows:pd.concat(rows,ignore_index=True).to_csv(w/'positions.csv',index=False)
    if fits:pd.DataFrame(fits).to_csv(w/'fits.csv',index=False)
    info['solutions']=len(fits)
    return info
def run(minutes):
    end=time.monotonic()+60*minutes
    ex=all_visits()
    lib=compiler()
    p,a=tables()
    _,_,u=survey(130,look=False)
    while True:
        for path in sorted(dest.glob('??.json')):
            if (ROOT/'halt').exists() or (out/'stop').exists() or (dest/'stop').exists():return
            k=int(path.stem)
            w=dest/f'{k:02d}'
            w.mkdir(exist_ok=True)
            if (w/'stats.json').exists():continue
            t=p.loc[k]
            x=a.loc[int(t.i)]
            b=u[u.oid==int(x['name'])].sort_values('utc')
            d=frame(k,ex)
            d=d[(abs(d.V-x.mag)<1.17)&(d['flags']==0)&(d.fwhm/d.seeing).between(.59,1.60)].copy().reset_index(drop=True)
            print('input',k,len(b),len(d),flush=True)
            if len(d)>95000:continue
            try:z=process(k,w,x,b,d,(x.ra,x.dec),lib)
            except RuntimeError as e:
                print('error',k,str(e)[:125],flush=True)
                z=dict(field=k,error=str(e)[:125])
            if z is not None:(w/'stats.json').write_text(json.dumps(z,default=int))
        if time.monotonic()>=end:return
        time.sleep(59)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=int,default=0)
    run(p.parse_args().minutes)
