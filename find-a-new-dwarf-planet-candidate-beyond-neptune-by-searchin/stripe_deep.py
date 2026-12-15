"""Search the independent Legacy Surveys DR10 stack at each Sloan endpoint."""
from stripe_check import *
from control import reference,fits
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter
import warnings


def analyze(u,layer='ls-dr10'):
    with fits.open(reference('stripe-'+u.id,u.ra,u.dec,layer=layer,size=128)) as hd,warnings.catch_warnings():
        warnings.simplefilter('ignore')
        image=hd[0].data
        head=hd[0].header
        w=WCS(head,naxis=2)
        x,y=w.all_world2pix([[u.ra,u.dec]],0)[0]
        z=[]
        for j,im in enumerate(image):
            if im.ndim!=2 or np.count_nonzero(im)<100:continue
            if head.get('BAND'+str(j),'griz'[j])!='griz'[j]:raise ValueError('unexpected band order')
            h=gaussian_filter(im.astype(float),1.7)-gaussian_filter(im.astype(float),6.)
            b,a=np.indices(im.shape)
            d=np.hypot(a-x,b-y)
            c=h[(d>14)&(d<52)]
            m=np.nanmedian(c)
            err=1.4826*np.nanmedian(abs(c-m))
            if err<=0:continue
            q=(h-m)/err
            j0,k0=np.unravel_index(np.argmax(np.where(d<4,q,-np.inf)),q.shape)
            z.append(dict(id=u.id,band='griz'[j],sn=q[round(y),round(x)],peak=q[j0,k0],sep=d[j0,k0]*.262))
        return pd.DataFrame(z)


def run(minutes):
    end=time.monotonic()+60*minutes
    attempted=set()
    while True:
        for p in sorted(out.glob('???/sources.csv')):
            if int(p.parent.name)<18:continue
            for u in pd.read_csv(p).itertuples():
                if (ROOT/'halt').exists() or (folder/'stop').exists():return
                dest=p.parent/(u.id+'-dr10.csv')
                check=p.parent/(u.id+'-checks.json')
                if dest.exists() or u.id in attempted or not check.exists():continue
                result=json.loads(check.read_text())
                if result.get('skybot') or (result['closest'] or 999)<.7:continue
                attempted.add(u.id)
                print('test',p.parent.name,u.id,flush=True)
                try:
                    h=analyze(u)
                    if len(h):
                        h.to_csv(dest,index=False)
                        print('central',h.sn.round(2).to_list(),'peak',h.peak.round(2).to_list(),flush=True)
                except Exception as e:
                    print('error',type(e).__name__,str(e)[:90],flush=True)
                    if any(str(k) in str(e)[:8] for k in [401,403,429]):return
                time.sleep(18)
        if time.monotonic()>=end:return
        time.sleep(65)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=int,default=0)
    run(p.parse_args().minutes)
