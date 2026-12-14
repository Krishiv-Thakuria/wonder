"""Explore a fourth season using the MG352 DECam position and fixed controls."""
from fink_three import datasets,solve,compare,elements_sigma
from fink_cutouts import center,request,frames,score,unproject,three_model,visits,mad
from sky import vec,norm,AS,DATA,dtype
from astropy.time import Time
from fink_archive import ROOT
import pandas as pd,numpy as np

def test():
    tag='2025_MG352'
    _,p,parts,start,epoch=next(x for x in datasets() if x[0]==tag)
    f=three_model(p,tag)
    rd=f.predict([58757.11620822006],'W84')[0][0]
    archive=request(tag+'-c4d_191001_024635',*rd,size=156)
    info=[]
    for frame in frames(archive):
        point=score(frame,rd)
        if point is not None:info.append(point)
    print('same position',[(q['exp'],round(q['sn'],3)) for q in info])
    r=pd.Series(next(q for q in info if q['exp']==899744))
    print('central score',r.sn,'comparison count',r.exceed,r.n,'mag',r.mag)
    frame=next(q for q in frames(archive) if q[0]['expnum']==899744)
    result=center(frame,rd)
    if result is None or norm(result[:2])>.6:raise ValueError('centroid failed')
    xy=unproject(result[None,:2],rd)[0]
    print('measured',r.mjd,xy,'delta',result,'distance',norm(result[:2]))
    b=np.zeros(1,dtype=dtype)
    b['code']=b'W84'
    b['mjd']=r.mjd
    b['ra'],b['dec']=xy
    b['mag']=r.mag
    b['band']=b'i'
    a=[parts[0],b,parts[1],parts[2]]
    data=np.concatenate(a)
    f=solve(data,start,epoch)
    rec=elements_sigma(f)
    print('tentative joint',len(data),f.rms,norm(f.res).max(),rec['a'],rec['aSigma'])
    for k,o in enumerate(a):
        keep=np.concatenate([w for i,w in enumerate(a) if i!=k])
        g=solve(keep,start,epoch)
        print('omit',Time(o['mjd'][0],format='mjd').iso[:4],{u:round(float(v),5) for u,v in compare(g,o).items()})
    np.savez(p/(tag+'-four.npz'),epoch=f.epoch,state=f.state,cov=f.cov)
    return f

def pair():
    # Reproduce just the two first successful target cutouts in time
    # of retrieval. The complete field tests live in fink_cutouts.py.
    tag='2025_MG352'
    p=ROOT/'cone49_4320'
    f=three_model(p,tag)
    grid=np.mgrid[-14:15,-14:15].reshape(2,-1).T*4
    grid=np.vstack([[0,0],grid[norm(grid)>14]])
    signals=[]
    for label,wanted in [('c4d_191001_024635',899744),('c4d_190627_051102',867377)]:
        mjd=next(v[1] for v in visits[tag] if v[0]==label)
        rd=f.predict([mjd],'W84')[0][0]
        archive=request(tag+'-'+label,*rd,size=156)
        fixed=[]
        for frame in frames(archive):
            m=score(frame,rd)
            if not m:continue
            if m['exp']==wanted:
                signals.append(score(frame,rd,grid))
                print(label,'central',m['sn'],'controls',m['exceed'],m['n'],'centroid',center(frame,rd))
            else:fixed.append(m['sn'])
        print('other measurements at this position',len(fixed),'highest',max(fixed))
    if len(signals)!=2:raise ValueError('incomplete pair')
    z=np.clip(np.array(signals),-4.,5.)
    good=np.all(np.isfinite(z),axis=0)
    s=z[:,good].sum(axis=0)
    print('combined',round((s[0]-np.median(s[1:]))/mad(s[1:]),4),
          'controls',sum(s[1:]>=s[0]),len(s)-1)

def extra(p,tag,f,exclude=()):
    obs=pd.read_csv(p/(tag+'-forced.csv'))
    for r in obs[obs.target].itertuples():
        if r.exp in exclude:continue
        path=request(r.tag,r.pred_ra,r.pred_dec,size=156)
        frame=next(q for q in frames(path) if q[0]['expnum']==r.exp)
        pos,c,_=f.predict([r.mjd],'W84')
        m=score(frame,pos[0])
        if not m:continue
        est=center(frame,pos[0])
        print(tag,'extra',m['exp'],m['band'],round(np.sqrt(np.linalg.eigvalsh(c)[0,-1]),3),
              'signal',round(m['sn'],3),'controls',m['exceed'],m['n'],
              'delta',None if est is None else est.round(3))

if __name__=='__main__':
    import sys
    f=test()
    if '--pair' in sys.argv:pair()
    if '--additional' not in sys.argv:sys.exit(0)
    extra(ROOT/'cone49_4320','2025_MG352',f,[899744])
    tag='2025_MZ351'
    p=ROOT/'cone9_4320'
    f=three_model(p,tag)
    s=np.load(p/'MZ351-W84.npz')
    f.state,f.cov=s['state'],s['cov']
    extra(p,tag,f)
