"""Fetch CFHT MegaCam sections selected with CADC SSOIS and JPL Horizons."""
from track import *
from astropy.io import fits
from astropy.wcs import WCS
import time,re,warnings
warnings.filterwarnings('ignore',category=Warning,module='astropy.wcs')
cache=Path('data')
cache.mkdir(exist_ok=True)
def fetch(url,path):
    if path.exists():return
    tmp=path.with_suffix('.part')
    subprocess.run(['curl','-gfsSL','--max-time','240','--retry','2','--max-filesize','30000000',url,'-o',str(tmp)],check=True)
    tmp.rename(path)
    time.sleep(3)
def inventory():
    p=cache/'sso.tsv'
    fetch('https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/cadcbin/ssos/ssosclf.pl?search=bynameCADC&object=444030&epoch1=2001-01-01&epoch2=2026-12-14&format=tsv',p)
    return list(csv.DictReader(p.open(),delimiter='\t'))
def ephem(rs,center=False):
    jd=[float(r['MJD'])+2400000.5+(0 if center else float(r['Exptime'])/172800) for r in rs]
    params=dict(format='text',COMMAND="'444030;'",EPHEM_TYPE="'OBSERVER'",CENTER="'568@399'",TLIST="'"+' '.join(map(str,jd))+"'",ANG_FORMAT="'DEG'",QUANTITIES="'1,20'",CSV_FORMAT="'YES'",CAL_FORMAT="'JD'",OBJ_DATA="'NO'",EXTRA_PREC="'YES'")
    p=cache/('cfhtmid.txt' if center else 'cfhttrack.txt')
    fetch('https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(params),p)
    rows=p.read_text().split('$$SOE')[1].split('$$EOE')[0].strip().splitlines()
    vals=np.array([[float(f[i]) for i in [0,3,4,5]] for f in csv.reader(rows)])
    assert np.max(abs(vals[:,0]-jd))<.0001
    return vals
def table():
    rs=sorted([r for r in inventory() if r['Telescope/Instrument']=='CFHT/MegaCam' and 59820<float(r['MJD'])<59841],key=lambda r:float(r['MJD']))
    return list(zip(rs,ephem(rs)))
def chips(p):
    cards=[];index=0
    for s in p.read_text(encoding='latin1').splitlines():
        if s[:8].strip()=='END':
            if index:
                h=fits.Header.fromstring(''.join(cards))
                yield index,h,WCS(h,naxis=2)
            index+=1
            cards=[]
        else:cards.append(s[:80].ljust(80))
def locate(r,e):
    name=r['Image']
    assert re.fullmatch(r'\d+p',name)
    url='https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/data/pub/CFHT/'+name+'.fits.fz'
    path=cache/(name+'.head')
    fetch(url+'?META=true',path)
    for i,h,w in chips(path):
        u,v=w.all_world2pix([e[1:3]],1)[0]
        if not (0<u<=h['ZNAXIS1'] and 0<v<=h['ZNAXIS2']):continue
        x0=max(1,int(u)-380);y0=max(1,int(v)-380)
        x1=min(h['ZNAXIS1'],int(u)+380);y1=min(h['ZNAXIS2'],int(v)+380)
        f=cache/(name+'-cut.fits')
        print(name,i,u,v,x0,y0,flush=True)
        fetch(url+'?cutout='+urllib.parse.quote(f'[{i}][{x0}:{x1},{y0}:{y1}]'),f)
        return f,w,u-x0,v-y0
    print('gap',name,flush=True)
if __name__=='__main__':
    for r,e in table():locate(r,e)
