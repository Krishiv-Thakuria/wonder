"""Revisit the public exposures using their midpoints from the NOIRLab query."""
from fink_decams import ROOT,three_model,inspect,np,pd
from legacy import request,frames,score
from pixels import mad,unproject
from sky import norm
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares
from astropy.wcs import WCS,FITSFixedWarning
import warnings

# NOIRLab exposure IDs and midpoint MJDs for replay if the wide query fails.
visits={
    '2025_MG352':[
        ('c4d_191001_024635', 58757.11620822006, 'i'),
        ('c4d_211115_014724', 59533.07511136967, 'z'),
        ('c4d_210926_001941', 59483.01419815433, 'g'),
        ('c4d_210818_055016', 59444.24376993572, 'i'),
        ('c4d_190809_042742', 58704.1864267631, 'i'),
        ('c4d_210719_035856', 59414.166447073054, 'i'),
        ('c4d_190627_051102', 58661.216524296855, 'g'),
        ('c4d_190604_091107', 58638.38325183235, 'g'),
        ('c4d_190604_084456', 58638.36506235468, 'g'),
    ],
    '2025_MZ351':[
        ('c4d_210423_041905', 59327.18044451499, 'i'),
        ('c4d_210423_042503', 59327.18459338421, 'i'),
        ('c4d_210504_051012', 59338.21594876023, 'i'),
        ('c4d_210727_023545', 59422.10868319494, 'z'),
        ('c4d_190513_044029', 58616.19530156347, 'i'),
        ('c4d_190602_044929', 58636.20155325073, 'g'),
        ('c4d_190608_031812', 58642.138164831784, 'g'),
        ('c4d_190608_032011', 58642.13954023483, 'g'),
    ],
}

def reload(p,tag):
    d=pd.DataFrame(visits[tag],columns=['id','mjd','band'])
    pos,cov,_=three_model(p,tag).predict(d.mjd.values,'W84')
    d['pred_ra'],d['pred_dec']=pos.T
    d['sigmax']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
    d['dist']=np.arange(len(d))
    d['exposure']=90.
    inspect(tag,p,d)

def center(frame,rd):
    r,h,im,psf=frame
    if psf is None:return None
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',FITSFixedWarning)
        w=WCS(h,naxis=2)
    x,y=w.all_world2pix([rd],0,quiet=True)[0]
    iy,ix=np.mgrid[-9:10,-9:10].reshape(2,-1)
    cx,cy=int(round(x)),int(round(y))
    signal=im[cy+iy,cx+ix]
    noise=mad(signal)
    if not np.isfinite(noise) or noise<=0:return None
    B=np.linalg.qr(np.column_stack([np.ones(len(ix)),ix,iy]))[0]
    def project(v):return v-B@(B.T@v)
    cut=project(signal)
    def resid(d):
        sx,sy=w.all_world2pix(unproject(d[None],rd),0,quiet=True)[0]
        core=map_coordinates(psf,[iy+cy-sy+(psf.shape[0]-1)/2,ix+cx-sx+(psf.shape[1]-1)/2])
        k=project(core)
        return (cut-k*max(0.,k@cut/(k@k)))/noise
    opt=least_squares(resid,[0.,0.],bounds=(-1.2,1.2),diff_step=1.e-4)
    res=opt.x
    if np.linalg.matrix_rank(opt.jac)<2:return None
    err=np.sqrt(np.linalg.inv(opt.jac.T@opt.jac).diagonal())
    return np.r_[res,err]

def check(p,tag):
    path=p/(tag+'-forced.csv')
    if not path.exists():return
    d=pd.read_csv(path)
    t=d[d.target].drop_duplicates('exp')
    grid=np.mgrid[-14:15,-14:15].reshape(2,-1).T*4
    grid=np.vstack([[0,0],grid[norm(grid)>14]])
    out=[]
    for r in t.itertuples():
        rd=[r.pred_ra,r.pred_dec]
        path=request(r.tag,*rd,size=156)
        frame=next(f for f in frames(path) if f[0]['expnum']==r.exp)
        z=score(frame,rd,grid)
        if abs(z[0]-r.sn)>.001:raise ValueError('changed flux')
        v=center(frame,rd)
        sky=d[(d.tag==r.tag)&(~d.target)]
        print(tag,r.exp,r.band,round(r.sn,3),'centroid and errors',np.round(v,3) if v is not None else None,
              'same-sky controls',len(sky),'largest',round(sky.sn.max(),3),flush=True)
        out.append(z)
    z=np.array(out)
    if not len(z):return
    for sel in [np.ones(len(t),bool),*(t.band.values==b for b in t.band.unique())]:
        if np.sum(sel)<2:continue
        # Standardize each exposure locally, clip and combine equally.
        a=np.clip(z[sel],-4.,5.)
        good=np.all(np.isfinite(a),axis=0)
        stack=a[:,good].sum(axis=0)
        print('stack',t.exp.values[sel],'higher',sum(stack[1:]>=stack[0]),
              '/',len(stack)-1,'score',round((stack[0]-np.median(stack[1:]))/mad(stack[1:]),3))
if __name__=='__main__':
    import sys
    for tag in visits:
        p=next(ROOT.glob('cone*/'+tag+'-three.npz')).parent
        if '--download' in sys.argv:reload(p,tag)
        check(p,tag)
