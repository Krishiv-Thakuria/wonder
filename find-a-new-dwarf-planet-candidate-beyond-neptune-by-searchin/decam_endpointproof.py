"""Rebuild the September selection with the nine later checks still hidden."""
from decam_endpointmotion import *
from decam_endpointreplay import load
from decam_endpointseptember import test
import hashlib,gzip,tempfile,shutil
from pathlib import Path

packet=Path('measurements/september-2019')
first=[898789,898790,898791,898793,899120]
def export(w):
    packet.mkdir(exist_ok=True)
    p=w/'forecast'
    a=w/'astrometry'
    q=pd.read_csv(a/'twonights'/'plan.csv')
    assert len(q)==14
    q[['expnum','night','mid','ra','dec','spread']].to_csv(packet/'forecasts.csv',index=False)
    for v in ['dr10.csv','plan.csv']:shutil.copyfile(p/v,packet/v)
    for v in ['motion.csv','family.csv']:shutil.copyfile(a/v,packet/v)
    rows=[]
    for i in q.expnum:
        data=(p/f'{i}.fits').read_bytes()
        (packet/f'{i}.fits.gz').write_bytes(gzip.compress(data,compresslevel=6,mtime=0))
        rows.append(dict(expnum=i,reserved=i not in first,sha256=hashlib.sha256(data).hexdigest()))
    pd.DataFrame(rows).to_csv(packet/'manifest.csv',index=False)

def copy_images(p,reserved):
    y=pd.read_csv(packet/'manifest.csv')
    for r in y[y.reserved==reserved].itertuples():
        assert (r.expnum in first)!=reserved
        raw=gzip.decompress((packet/f'{r.expnum}.fits.gz').read_bytes())
        assert hashlib.sha256(raw).hexdigest()==r.sha256
        (p/f'{r.expnum}.fits').write_bytes(raw)

def replay():
    with tempfile.TemporaryDirectory() as tmp:
        w=Path(tmp)
        load(w)
        p=w/'forecast'
        h=w/'astrometry'
        h.mkdir()
        # Use the saved August family, preserving the integer trial indices.
        for v in ['motion.csv','family.csv']:shutil.copyfile(packet/v,h/v)
        for v in ['plan.csv','dr10.csv']:shutil.copyfile(packet/v,p/v)
        copy_images(p,False)
        best=test(w)
        assert 45 in best.k.to_list()
        assert np.allclose(best.loc[best.k==45,['dx','dy']],[[1.5,1.25]])
        check(w,True)
        z=pd.read_csv(h/'twonights'/'plan.csv')
        fixed=pd.read_csv(packet/'forecasts.csv')
        assert (z.expnum==fixed.expnum).all() and z.score.notna().sum()==5
        miss=AS*norm(vec(z.ra,z.dec)-vec(fixed.ra,fixed.dec))
        print('maximum change from fixed positions in arcsec',max(miss))
        assert max(miss)<.005
        copy_images(p,True)
        a,b=sample(w)
        assert sum(a.reserved)==9 and len(a)==14
        m=np.clip(b[a.reserved],-5.,6.).mean(axis=0)
        assert sum(m[1:]>=m[0])==8 and abs(m[0]-3.329)<.005
        v=directions(w,a)
        assert (v.loc[v.groupby('selection').maximum.idxmax(),'factor']==1.).all()
        x,r,f=combined(w,a)
        assert len(x)==22 and abs(f.rms-.2085)<.002
        assert abs(elements(f.state)['r']-45.84)<.05
        # Conventional reflected-light diameter relation. H is only a proxy.
        H=r.H.iat[0]
        print('D at assumed geometric albedos .04, .08, .12',
              np.round(1329*10**(-.2*H)/np.sqrt([.04,.08,.12]),2))
        print('albedo needed at 400 km',(1329*10**(-.2*H)/400.)**2)

if __name__=='__main__':replay()
