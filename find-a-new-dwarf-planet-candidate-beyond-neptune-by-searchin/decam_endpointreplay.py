"""Replay the three-night DECam pixel search and fixed August tests offline."""
import shutil,tempfile,hashlib,gzip
from pathlib import Path
from decam_endpointcenter import *
from decam_endpointtrace import check
from decam_endpointseptember import test
packet=Path('measurements/august-2019')
def export(w):
    packet.mkdir(exist_ok=True)
    x=pd.read_csv(w/'motion.csv')
    assert len(x)==13
    x.to_csv(packet/'motion.csv',index=False)
    y,loc=setpaths(w)
    y=y[y.night<=58724]
    assert len(y)==18
    d=pd.read_csv(w/'pixels.csv')
    d=d[d.expnum.isin(list(y.expnum)+list(x.expnum)+list(plan(w).expnum))]
    d.to_csv(packet/'pixels.csv',index=False)
    rows=[]
    for r in y.itertuples():
        p=loc[r.expnum]
        data=(p/f'{r.expnum}.fits').read_bytes()
        f=packet/f'{r.expnum}.fits.gz'
        f.write_bytes(gzip.compress(data,compresslevel=6,mtime=0))
        rows.append(dict(expnum=r.expnum,folder=p.name,sha256=hashlib.sha256(data).hexdigest()))
    pd.DataFrame(rows).to_csv(packet/'manifest.csv',index=False)
    paths(w).to_csv(packet/'predictions.csv',index=False)
    shutil.copyfile(w/'other'/'tractor.csv',packet/'background.csv')
def load(w):
    for folder in ['chips','other','forecast']:(w/folder).mkdir()
    for f in ['motion.csv','pixels.csv']:shutil.copyfile(packet/f,w/f)
    shutil.copyfile(packet/'predictions.csv',w/'other'/'top.csv')
    for r in pd.read_csv(packet/'manifest.csv').itertuples():
        assert r.folder in ['chips','other','forecast']
        raw=gzip.decompress((packet/f'{r.expnum}.fits.gz').read_bytes())
        assert hashlib.sha256(raw).hexdigest()==r.sha256
        (w/r.folder/f'{r.expnum}.fits').write_bytes(raw)
def replay():
    with tempfile.TemporaryDirectory() as tmp:
        w=Path(tmp)
        load(w)
        q=summarize(w)
        assert len(q)==35 and (q.groupby('r').n.sum()==18).all()
        x,s=arc(w)
        assert len(x)==18 and s.r.min()<44. and s.r.max()>64.
        fine=np.mgrid[-2.535:-2.295:.0025,-1.17:-.928:.0025].reshape(2,-1).T
        h=check(w,fine)
        a=h.nlargest(450,'weak')
        d=paths(w)
        for r in d.itertuples():
            assert np.any((abs(a.r-r.r)<1.e-6)&(abs(a.mx-r.mx)<1.e-6)&(abs(a.my-r.my)<1.e-6))
        print('recovered all seven forecasts')
        return q
if __name__=='__main__':replay()
