"""Repeat the XMM-LSS search at fainter fluxes, with overlapping outer cones."""
import rubin_dec_sky as widefield
import rubin_dec_link as linker
from rubin_dec_sky import *
output=wide/'lower'
def grids():
    x,y=centers_deep[0]
    yield x,y,1.92
    for rad in (2.70,5.40):
        n=round(6.*rad/2.70)
        for u in np.arange(n)*np.pi*2/n:
            yield round(x+rad*np.cos(u)/np.cos(np.radians(y)),6),round(y+rad*np.sin(u),6),1.76
def get(i):
    return widefield.getone(i,460,grids)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=1)
    p.add_argument('--link',action='store_true')
    p.add_argument('--minutes',type=float,default=0.)
    a=p.parse_args()
    if a.link:linker.run(a.minutes,output,grids,get)
    else:widefield.gather(a.start,a.stop,output,grids,get)
