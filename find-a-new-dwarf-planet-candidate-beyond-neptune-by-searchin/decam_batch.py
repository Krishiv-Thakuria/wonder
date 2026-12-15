"""Plan all independent southern DECam predictions before examining exposure 562034."""
from decam_gravity import *
from pathlib import Path
from rubin_legacy import bands
from decam import fits,WCS,warnings,FITSFixedWarning
from plane_chips import find_archive
import hashlib
bundle=out/'bundle'
saved=Path('measurements')/'southern'
def data():
    s=pd.read_csv(out/'seeds.csv.gz')
    s=s[(s.dec==-66)&(s.ra==318)].copy()
    s['trial']=s.index
    d=pd.read_csv(out/'measurements.csv',dtype={'code':str,'source':str})
    d=d[d.uid.isin(set(map(int,' '.join(s.ids).split())))]
    r=pd.read_csv(out/'plan-57845.csv')
    r=r[r.expnum==562034].copy()
    return s,d,r
def plan(s,d,r):
    r=r.iloc[0]
    g=Gravity(55000.,61000.)
    rows=[]
    for j,a in s.sort_values('loss').iterrows():
        if (ROOT/'halt').exists() or (bundle/'stop').exists():raise SystemExit
        b=d[d.uid.isin(list(map(int,a.ids.split())))]
        try:
            f=solve(b,a,g)
            e=elements(f.state)
            rd,c,_=f.predict(np.array([r.mid]),'W84')
            v=b.V.median()
            H=np.nanmedian(b.V-5*np.log10(e['r']*norm(f.state[:3]-f.obs)))
            sep=AS*norm(vec(*rd[0])-vec(r.ra,r.dec))/3600.
            sigma=np.sqrt(np.max(np.linalg.eigvalsh(c)))
            rows.append(dict(trial=a.trial,epoch=f.epoch,p=chi2.sf(f.chi2,len(b)*2-6),rms=f.rms,
                    V=v,dV=np.ptp(b.V),H=H,mag=v-bands[r['filter']],margin=r.depth95+bands[r['filter']]-v,
                    ra=rd[0,0],dec=rd[0,1],gap=min(abs(b.mjd-r.mid)),sep=sep,sigma=sigma,**e,
                    **dict(zip(cols,f.state))))
        except (ValueError,np.linalg.LinAlgError) as exc:print(a.trial,str(exc)[:68],flush=True)
        if len(rows)%50==0:print('fit',len(rows),flush=True)
    x=pd.DataFrame(rows)
    x['selected']=(x.e<1.)&(x.gap>.55)&(x.sep<1.09)&(x.sigma<1.1)&(x.margin>-.3)&(x.H<6.35)
    b=x[x.selected]
    print('orbits',len(x),'test',len(b),'p>.01',sum(b.p>.01),flush=True)
    print(b.nsmallest(7,'rms')[['trial','rms','r','q','H','p','gap','sigma','mag','dV']].round(4).to_string(index=False),flush=True)
    return x
def freeze():
    saved.mkdir(exist_ok=True)
    s,d,r=data()
    for k,v in [('seeds',s),('obs',d),('exposure',r)]:
        v.to_csv(saved/(k+'.csv'),index=False)
    plan(s,d,r).to_csv(saved/'plans.csv',index=False)
def cut(filepath,base=saved,dest=bundle,checksum='4c41962598e21938990a633872b58440'):
    with filepath.open('rb') as f:
        if hashlib.file_digest(f,'md5').hexdigest()!=checksum:raise ValueError('archive checksum')
    a=pd.read_csv(base/'plans.csv')
    a=a[a.selected].copy()
    rows=[]
    images={}
    with fits.open(filepath,memmap=False) as hd:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',FITSFixedWarning)
            for h in hd[1:]:
                if not h.is_image or len(h.shape)!=2:continue
                w=WCS(h.header,naxis=2)
                pix=w.all_world2pix(a[['ra','dec']].values,0,quiet=True)
                for t,(x,y) in zip(a.itertuples(),pix):
                    if min(x,y,h.shape[1]-x,h.shape[0]-y)<43 or not np.isfinite(x+y):continue
                    key=str(t.trial)
                    if key in images:continue
                    i,j=round(x)-40,round(y)-40
                    im=h.data[j:j+81,i:i+81].copy()
                    if im.shape!=(81,81):continue
                    images[key]=im
                    rows.append(dict(trial=t.trial,chip=h.name,x=x-i,y=y-j,x0=i,y0=j))
    pd.DataFrame(rows).to_csv(dest/'detectors.csv',index=False)
    np.savez_compressed(dest/'chips.npz',**images)
    with np.load(dest/'chips.npz') as z:
        for k,v in images.items():np.testing.assert_array_equal(v,z[k])
    print('detectors',len(set(r['chip'] for r in rows)),'cutouts',len(rows),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--prepare',action='store_true')
    p.add_argument('--cut',type=Path)
    a=p.parse_args()
    if a.prepare:freeze()
    if a.cut:cut(a.cut)
