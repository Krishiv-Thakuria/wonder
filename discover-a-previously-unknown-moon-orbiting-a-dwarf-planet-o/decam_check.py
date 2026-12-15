"""Identify the primary and possible secondary light in DECam sections."""
from decam_nt import *
from ground import peak
from gaia import gaia
from scipy import ndimage as ndi
def positions():
    data=rows()
    jd=np.array([float(r['MJD'])+2400000.5 for r in data])
    params=dict(format='text',COMMAND="'444030;'",EPHEM_TYPE="'OBSERVER'",CENTER="'W84@399'",TLIST="'"+' '.join(map(str,sorted(jd)))+"'",ANG_FORMAT="'DEG'",QUANTITIES="'1,3,20'",CSV_FORMAT="'YES'",CAL_FORMAT="'JD'",OBJ_DATA="'NO'",EXTRA_PREC="'YES'")
    p=cache/'decamrates.txt'
    fetch('https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(params),p)
    lines=p.read_text().split('$$SOE')[1].split('$$EOE')[0].strip().splitlines()
    vals=np.array([[float(f[i]) for i in [0,3,4,7,5,6]] for f in csv.reader(lines)])
    assert np.max(abs(vals[:,0]-sorted(jd)))<.0001
    return vals[np.argsort(np.argsort(jd))]
def cutout(k,e):
    f=cache/(choices[k]+'.fits.fz')
    if not f.exists():return
    with fits.open(f) as h:
        for ext in h[1:]:
            if ext.header.get('NAXIS')!=2:continue
            w=WCS(ext.header,naxis=2)
            u,v=w.all_world2pix([e[1:3]],0)[0]
            if not (0<=u<ext.shape[1] and 0<=v<ext.shape[0]):continue
            x0=max(int(u)-300,0);y0=max(int(v)-300,0)
            a=ext.section[y0:int(v)+301,x0:int(u)+301].astype(float)
            print(choices[k],ext.name,'xy',round(u,2),round(v,2),'cut',a.shape,flush=True)
            return a,w,np.array([x0,y0])
        print(choices[k],'no detector',flush=True)
def inspect(k,e):
    d=cutout(k,e)
    if d is None:return
    a,w,origin=d
    a-=np.nanmedian(a)
    sig=np.nanmedian(abs(a))*1.4826
    tag='decam'+str(k)
    g=cache/f'gaia{tag}.csv'
    if not g.exists():gaia(tag,*e[1:3])
    cat=np.genfromtxt(g,delimiter=',',skip_header=1)
    dec=np.cos(np.deg2rad(e[2]))
    sky=cat[:,1:3]+np.nan_to_num(cat[:,3:5])*((e[0]-2457388.5)/365.25)/3600000/[dec,1]
    ref=w.all_world2pix(sky,0)-origin
    off=[];peaks=[]
    for x,y in ref:
        if min(x,y,a.shape[1]-x,a.shape[0]-y)<16:continue
        z=peak(a,x,y,k=9)
        if 18*sig<z[2]<26000 and np.linalg.norm(z[:2]-[x,y])<4:
            off.append(z[:2]-[x,y]);peaks.append(z)
    if len(off)<3:print('not enough reference stars');return
    med=np.median(off,axis=0)
    center=w.all_world2pix([e[1:3]],0)[0]-origin
    M=w.all_world2pix(e[1:3]+np.diag([1/dec,1])/3600,0)-origin-center
    f=peak(a,*(center+med),k=9)
    print('refs',len(off),'median rms pix',round(np.median(np.linalg.norm(off-med,axis=1)),3),'offset from prediction',np.round(f[:2]-center-med,2),'peak S/N',round(f[2]/sig,2),'widths',np.round(f[3:6],3),'refs',np.round(np.median(peaks,axis=0)[3:6],3))
    # Reject fits drawn off the ephemeris by unrelated light.
    widths=f[3:5]/np.median(peaks,axis=0)[3:5]
    if np.linalg.norm(f[:2]-center-med)>1 or np.any(abs(widths-1)>.4):
        print('reject position or width',choices[k])
        return
    return a,f,np.array(peaks),sig,M
if __name__=='__main__':
    for k,e in enumerate(positions()[:int(sys.argv[1])]):inspect(k,e)
