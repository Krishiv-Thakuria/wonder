from pixels import *
from scipy.ndimage import gaussian_filter, maximum_filter
import warnings
warnings.filterwarnings('ignore',category=Warning,module='astropy')
for arg in sys.argv[1:]:
    key,side=arg.split(':')
    for i,h in enumerate(frames(key,side)):
        if not (cache/(path(h).split('/')[-1]+'.cut.fits')).exists():continue
        im,hdr=fetch(h); w=WCS(hdr); x,y=w.all_world2pix([[h['ra'],h['dec']]],0)[0];p=gaussian_filter(im-np.nanmedian(im),float(h['seeing'])/2.355);y1,x1=np.where(p==maximum_filter(p,5)); sep=np.hypot(x1-x,y1-y); noise=np.median(abs(p))/.6745; sn=p[y1,x1]/noise
        print(key,i,'center',round(x,1),round(y,1),round(noise,2),'peaks (E,N,S/N)',[(round(float(x-x1[j]),1),round(float(y-y1[j]),1),round(float(sn[j]),1)) for j in np.argsort(sep) if sn[j]>3 and sep[j]<max(6,h['a3']+1)][:10])
