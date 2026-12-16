"""Fixed-orbit, fixed-pixel checks in images obtained after the May 2015 link."""
from decam_g5measure import *
import shutil
root=Path('measurements/g5-images')
def frames():
    return [('early',739512,739817),('early',739853,739817),('s30',1019496,1019262)]
def refs(n):
    return ('gaia.csv' if n==1019262 else f'gaia-{n}.csv',f'ps1-{n}.csv')
def freeze():
    root.mkdir(exist_ok=True)
    for prefix,k,n in frames():
        name=f'{prefix}-{k}.fits'
        shutil.copyfile(home/name,root/name)
        gn,pn=refs(n)
        g=pd.read_csv(home/gn)
        g[['source_id','ra','dec','pmra','pmdec','parallax','phot_g_mean_mag','ruwe']].to_csv(root/gn,index=False)
        a=pd.read_csv(home/pn)
        a[['objID','raMean','decMean','nDetections','iMeanPSFMag','iMeanPSFMagErr']].to_csv(root/pn,index=False)

def replay(save=False):
    plan=pd.read_csv(dest/'mosaic.csv').set_index('expnum',drop=False)
    x,r=data()
    f=solve(x,r)
    alt=solve(x[x.objectid!='131158_27930'],r)
    rows=[];signals=[];gaps=[]
    for prefix,k,n in frames():
        ga,ps=refs(n)
        v=plan.loc[k]
        z,y,u,_,_=one(root/f'{prefix}-{k}.fits',v,pd.read_csv(root/ga),pd.read_csv(root/ps))
        rows.append(z);signals.append(y);gaps.append(u)
    q=pd.DataFrame(rows)
    t=q.mid.to_numpy()
    u,c,_=alt.predict(t,'W84')
    q['omit_gap']=AS*norm(vec(*u.T)-vec(q.ra,q.dec))
    q['omit_major']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    p,_,_=f.predict(t,'W84')
    assert np.max(abs(AS*norm(vec(*p.T)-vec(q.ra,q.dec))-q.miss))<.001
    print(q[['expnum','value','nref','ncal','mag','above','n','miss','omit_gap','omit_major']].round(5).to_string(index=False))
    a=project(q[['ra','dec']].to_numpy()[:2],u[0])
    b=project(u[:2],u[0])
    print('2018 displacement measured',a[1]-a[0],'predicted omitting z',b[1]-b[0])
    assert q.value.iat[1]>8 and q.omit_gap.iat[1]<.07 and q.miss.max()<.26
    v=np.stack(signals);d=np.stack(gaps)
    z=pd.DataFrame(offsets(),columns=['east','north'])
    for j,k in enumerate(q.expnum):
        z[f's{k}']=v[j];z[f'd{k}']=d[j]
    for n in [2,3]:
        clean=np.isfinite(v[:n]).all(axis=0)&(d[:n].min(axis=0)>2.5)
        score=np.clip(v[:n],-5,5).sum(axis=0)
        assert clean[0]
        print('descriptive joint test',n,'equal or brighter',sum((score[1:]>=score[0])&clean[1:]),'of',sum(clean[1:]))
    if save:
        q.to_csv(root/'test.csv',index=False)
        z.to_csv(root/'controls.csv',index=False)
    return q
def recover():
    plan=pd.read_csv(dest/'mosaic.csv').set_index('expnum',drop=False)
    home.mkdir(exist_ok=True,parents=True)
    for prefix,n,_ in frames():
        if stop():return
        p=crop(plan.loc[n],prefix=prefix)
        if p is None:raise ValueError('target off detector')
        a,b=map(fits.getheader,[p,root/p.name])
        assert a['SHA256']==b['SHA256']
        time.sleep(89)
if __name__=='__main__':
    if '--freeze' in sys.argv:freeze()
    if '--retrieve' in sys.argv:recover()
    replay('--freeze' in sys.argv)
