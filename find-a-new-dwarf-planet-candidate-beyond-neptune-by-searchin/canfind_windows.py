"""Search other nights around separately measured sky velocities, allowing parallax curvature."""
from canfind_validate import *
from scipy.spatial import cKDTree
def options(t,d):
    u=vec(t.ra,t.dec)
    b=basis(u)[:2]
    h=(d.mid.to_numpy()-t.mjd)*24
    r=np.array([t.lo,t.hi])
    o=observer(np.array([t.mjd]),'W84')[0]
    rho=np.sqrt(r*r-o@o+(o@u)**2)-o@u
    obs=observer(d.mid.to_numpy(),'W84')
    diff=-AS*(obs-o)@b.T-h[:,None]*[t.ra0,t.dec0]
    paths=h[:,None,None]*np.array([t.vx,t.vy])+diff[:,None,:]/rho[:,None]
    mid=unit(u+paths.mean(axis=1)@b/AS)
    pad=5.+abs(h)*t.err*3.3+.000012*h*h+norm(paths[:,0]-paths[:,1])/2.
    ra,dec=lonlat(mid)
    sep=AS*norm(vec(d.ra,d.dec)-mid)
    return d.assign(pra=ra,pdec=dec,pad=pad,sep=sep)
def windows(d,ex):
    e=ex.copy()
    e['mid']=e.mjd+e.exptime/172800.
    e['night']=(e.mid-.6).astype(int)
    e['limitV']=e.depth95+e['filter'].str.lower().map({'g':-.43,'r':.3,'i':.54,'z':.68,'vr':.1})
    tree=cKDTree(vec(e.ra,e.dec))
    q=d[(d.smooth<4)&(d.sig>3.2)&(d.hmin<5.8)&(d.spread<1.55)]
    for t in q[~q.id.isin([i for pair in pairs for i in pair])].itertuples():
        x=e.iloc[tree.query_ball_point(vec(t.ra,t.dec),3.*3600/AS)]
        x=x[(abs(x.mid-t.mjd)<49)&(x.night!=int(t.mjd-.6))&(x.limitV>t.V-1.1)]
        if not len(x):continue
        a=options(t,x)
        near=a[(a.sep<3950+a['pad'])&(a['pad']<1150)].copy()
        if not len(near):continue
        near['score']=near.limitV-.45*near.fwhm-.00049*near.sep-.002*near['pad']
        near=near.sort_values(['score','expnum'],ascending=False)
        yield t,near
def sql(t,d):
    terms=[]
    for n,x in d.groupby('night'):
        u=vec(x.pra,x.pdec)
        m=unit(u.mean(axis=0))
        ra,dec=lonlat(m)
        r=max(x['pad']+AS*norm(u-m))/3600.
        terms.append(f'(q3c_radial_query(ra,dec,{ra:.8f},{dec:.8f},{r:.8f}) and mjd between {x.mjd.min()-.03:.6f} and {x.mjd.max()+.03:.6f})')
    return ('select id,ra,dec,mjd,ndet,deltamjd,nphot,flags,raerr,decerr,gmag,rmag,imag,zmag,vrmag,gerr,rerr,ierr,zerr,vrerr,fwhm,asemi,bsemi from nsc_dr2.object where ('+
        ' or '.join(terms)+f') and ndet<=23 and deltamjd<.37 and flags<=7 and least(gmag,rmag,imag,zmag,vrmag) between {t.V-1.9:.3f} and 25.6 limit 30000')
def live(show=False,start=0):
    ex=all_visits()
    b=pd.read_csv(folder/'measured.csv')
    b=b[b.source.str.split("-").str[1].astype(int)>=start]
    for t,y in windows(b,ex):
        p=folder/f'window-{t.id}'
        nights=y.night.drop_duplicates().head(16)
        a=y[y.night.isin(nights)]
        print(t.id,'span',round(t.span,2),'nights',y.night.nunique(),'visits',len(a),'pad',np.round([a['pad'].min(),a['pad'].max()],2),flush=True)
        if show:continue
        if (folder/'stop').exists() or (ROOT/'halt').exists():return
        p.mkdir(exist_ok=True)
        dest=p/'objects.csv.gz'
        if dest.exists():continue
        a.to_csv(p/'plan.csv',index=False)
        raw=nsc(sql(t,a),timeout=216)
        if not raw.startswith(b'id,ra,dec') or raw.count(b'\n')>=30000:raise ValueError(raw[:140])
        write(dest,raw)
        print('entries',raw.count(b'\n')-1,flush=True)
        time.sleep(100)
if __name__=='__main__':live()
