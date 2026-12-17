"""Orbit fits for all newly appended multi-night aliases in the fourth ITF sample."""
from daily_four import *
from anchors import Arc,vmag,colors
from sky import elements,AS,SYSTEM,vec,unit,dot,norm,stations
from orbit import Fit
from arc_nodes import limited
from season_fifth import predict,negative
cols=['x','y','z','vx','vy','vz']
inc=latest/'increment'
available=Path('measurements/dec16')
def split(a):
    names=np.char.strip(a['name'].astype(str))
    for name in np.unique(names):
        if not name:continue
        x=a[names==name]
        x=x[np.argsort(x['mjd'])]
        if len(x)<3 or np.ptp(x['mjd'])<.42 or np.ptp(x['mjd'])>4800:continue
        if any(c not in stations() for c in x['code']):continue
        yield name,x
def read():
    return np.fromfile(inc/'added.bin',dtype=dtype)
def export():
    available.mkdir(exist_ok=True)
    a=read()
    keep=set(pd.read_csv(inc/'pre.csv').name)
    d=pd.DataFrame(a[np.isin(np.char.strip(a['name'].astype(str)),list(keep))])
    for k in ('name','code','band'):d[k]=d[k].str.decode('ascii').str.strip()
    d.to_csv(available/'orbit-inputs.csv',index=False)
def input_sample():
    d=pd.read_csv(available/'orbit-inputs.csv',dtype={'name':str,'code':str,'band':str},keep_default_na=False,na_values={'mag':['']},converters={k:float for k in ('mjd','ra','dec')})
    a=np.empty(len(d),dtype=dtype)
    for k in dtype.names:a[k]=d[k].to_numpy()
    return a
def fits(replay=False):
    a=input_sample() if replay else read()
    lines=[]
    out=[]
    for j,(name,x) in enumerate(split(a)):
        if (ROOT/'halt').exists() or (latest/'stop').exists():return
        if j%50==0:print('alias',j,len(out),time.ctime(),flush=True)
        span=np.ptp(x['mjd'])
        diff=norm(vec(x['ra'][-1],x['dec'][-1])-vec(x['ra'][0],x['dec'][0]))*AS
        if diff>span*181.+3.:continue
        arc=Arc(x)
        radius=np.geomspace(24.,600.,312)
        st,c,err=arc.profile(radius,0.)
        # Use a permissive speed cut to allow a distant solution with a poor
        # first approximation. Keep an explicit bound check after fitting.
        ok=dot(st[:,3:],st[:,3:])*norm(st[:,:3])<3.2*SYSTEM
        if not ok.any():continue
        k=np.argmin(np.where(ok,c,np.inf))
        if err[k]>max(4.,span*.44):continue
        lines.append(dict(name=name,n=len(x),span=span,r0=radius[k],rms0=err[k]))
        f=Fit(x['mjd'],x['code'],x['ra'],x['dec'],arc.sig,epoch=arc.epoch)
        try:limited(f,st[k])
        except (ValueError,FloatingPointError,np.linalg.LinAlgError):continue
        e=elements(f.state)
        state=f.state
        if not np.isfinite(e['r']) or e['r']<20 or e['a']<0 or e['r']>1200 or f.rms>.7:continue
        rho=f.evaluate(state,f.t,f.obs)[2]
        mag=vmag(x)
        h=mag-5.*np.log10(e['r']*np.median(rho))
        cov=f.cov[:3,:3]
        rhat=unit(state[:3])
        sr=np.sqrt(max(0.,rhat@cov@rhat))
        rec=dict(name=name,n=len(x),nights=len(np.unique(x['mjd'].astype(int))),start=x['mjd'][0],
               end=x['mjd'][-1],span=span,ra=x['ra'][0],dec=x['dec'][0],V=mag,H=h,p400=(1329./400.)**2*10**(-.4*h),
               rms=f.rms,maxres=norm(f.res).max(),dr=sr,**e,epoch=f.epoch,**dict(zip(cols,state)))
        out.append(rec)
        if h<5.9:print('bright',name,len(x),np.round([span,e['r'],sr,h,e['inc'],f.rms],3),flush=True)
    print('fitted',len(lines),'bound',len(out),flush=True)
    if not replay:pd.DataFrame(lines).to_csv(inc/'pre.csv',index=False)
    d=pd.DataFrame(out).sort_values('H')
    if replay:
        expected=pd.read_csv(available/'multi.csv')
        assert d.name.tolist()==expected.name.tolist()
        assert np.allclose(d[cols],expected[cols],atol=3.e-7,rtol=1.e-7)
    else:d.to_csv(inc/'multi.csv',index=False)
    print(d[['name','n','nights','span','r','dr','H','p400','a','q','inc','rms']].round(3).head(12).to_string(index=False),flush=True)
if __name__=='__main__':
    if '--export' in sys.argv:export()
    else:fits('--replay' in sys.argv)
