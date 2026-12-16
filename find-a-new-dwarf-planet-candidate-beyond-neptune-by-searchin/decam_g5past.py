"""Test the published G5sd1ur orbit against additional DECam images and deep stacks."""
from decam_g5measure import *
from ps1_measure import filtered
from astropy.wcs import WCS,FITSFixedWarning
import shutil,warnings
past=Path('measurements/g5-past')
visits=[182992,182993,858182]
def freeze():
    past.mkdir(exist_ok=True)
    for k in visits:
        name=f'early-{k}.fits'
        shutil.copyfile(home/name,past/name)
    for k,b,label in [(182992,'r','oldref'),(858182,'i','ref19')]:
        g=pd.read_csv(home/f'gaia-{k}.csv')
        g[['source_id','ra','dec','pmra','pmdec','parallax','phot_g_mean_mag','ruwe']].to_csv(past/f'gaia-{k}.csv',index=False)
        p=pd.read_csv(home/f'ps1-{k}.csv')
        p[['objID','raMean','decMean','nDetections',b+'MeanPSFMag',b+'MeanPSFMagErr']].to_csv(past/f'ps1-{k}.csv',index=False)
        shutil.copyfile(home/label/'ls-dr10.fits',past/f'ls-{k}.fits')
    for ext in ['csv','fits']:
        shutil.copyfile(home/'oldref'/('ps1-r.'+ext),past/('ps1-r.'+ext))

def background(table):
    result=[]
    for n in [182992,858182]:
        r=table.loc[n]
        f=past/f'ls-{n}.fits'
        a,h=fits.getdata(f,header=True)
        assert a.shape[0]==4 and h['BANDS']=='griz'
        for band,m in zip(h['BANDS'],a):
            result.append(reference('LS DR10',band,r,m,h))
        if n==182992:
            a,h=fits.getdata(past/'ps1-r.fits',header=True)
            result.append(reference('PS1','r',r,a,h))
    print(pd.DataFrame(result).round(4).to_string(index=False))
    return pd.DataFrame(result)

def reference(survey,band,r,im,h):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',FITSFixedWarning)
        w=WCS(h,naxis=2)
    off=offsets()
    xy=unproject(off,[r.pra,r.pdec])
    x,y=w.all_world2pix(xy,0,quiet=True).T
    field,ok,noise=filtered(im,2.35)
    use=at(ok.astype(float),x,y)>.99
    assert use[0] and use.sum()>500
    z=at(field,x,y)
    return dict(expnum=r.expnum,survey=survey,band=band,response=z[0],above=sum(z[use]>=z[0])-1,n=use.sum()-1)

def frames(table):
    rows=[];values=[];mask=[]
    for num in visits:
        k=182992 if num==182993 else num
        g=pd.read_csv(past/f'gaia-{k}.csv')
        p=pd.read_csv(past/f'ps1-{k}.csv')
        z,v,d,_,_=one(past/f'early-{num}.fits',table.loc[num],g,p)
        rows.append(z)
        values.append(v)
        mask.append((d>2.5)&np.isfinite(v))
    q=pd.DataFrame(rows)
    print(q[['expnum','value','miss','nref','ncal','mag','above','n']].round(5).to_string(index=False))
    keep=mask[0]&mask[1]
    assert keep[0]
    joint=np.minimum(values[0],values[1])
    print('2013 both at least as strong as the weaker response',sum(keep[1:]&(joint[1:]>=joint[0])),'of',sum(keep[1:]))
    assert q.miss.max()<.26 and q.value.min()>3.
    return q

def augment(x,q):
    a=q.copy()
    a['objectid']='W84-'+a.expnum.astype(str)
    a['mjd']=a.mid
    # Conservative single-frame uncertainty floors and a shared-night penalty.
    a['sig']=np.maximum(.15,.264*a.errpix)
    a.loc[a.expnum.isin([182992,182993]),'sig']=np.hypot(a.loc[a.expnum.isin([182992,182993]),'sig'],.125)
    return pd.concat([x,a[x.columns]],ignore_index=True).sort_values('mjd').reset_index(drop=True)

def replay(save=False):
    table=pd.read_csv(dest/'mosaic.csv').set_index('expnum',drop=False)
    q=frames(table)
    bg=background(table)
    x,r=data()
    f=solve(x,r)
    base=plan(f,table.loc[visits].drop(columns=['ra','dec']))
    assert np.max(AS*norm(vec(base.pra,base.pdec)-vec(table.loc[visits].pra,table.loc[visits].pdec)))<.001
    # Repeat without using the previously selected 2019 May 13 position.
    g=solve(x[x.objectid!='131672_32556'],r)
    u,cv,_=g.predict(q.mid.to_numpy(),'W84')
    q['omit19']=AS*norm(vec(*u.T)-vec(q.ra,q.dec))
    q['major19']=np.sqrt(np.linalg.eigvalsh(cv)[:,1])
    print('without 2019',q[['expnum','omit19','major19']].round(4).to_string(index=False))
    y=augment(x,q)
    h=solve(y,r)
    el=elements(h.state)
    print('conditional',len(y),round(h.rms,4),round(h.chi2,3),{k:round(float(v),5) for k,v in el.items()})
    y['east'],y['north']=h.res.T
    if save:
        q.to_csv(past/'measure.csv',index=False)
        bg.to_csv(past/'static.csv',index=False)
        y.to_csv(past/'conditional.csv',index=False)
    return h
if __name__=='__main__':
    if '--freeze' in sys.argv:freeze()
    replay('--freeze' in sys.argv)
