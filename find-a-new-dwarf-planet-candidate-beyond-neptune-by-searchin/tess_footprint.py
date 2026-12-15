"""Verify center coordinates relative to the illuminated TESS detector region."""
from tess_clean import *


def check(name):
    a,b,s=point(name)
    raw=cut(a,b,s,3,3)
    with fits.open(io.BytesIO(raw)) as hd:
        h=hd[1].header
        start=h['TSTART']+56999.5
        stop=h['TSTOP']+56999.5
        w=frame(h)
        tr=geocentric(name,np.linspace(start,stop,26))
        xy=w.all_world2pix(np.column_stack(lonlat(tr)),0)
        physical=xy+[h['1CRV5P'],h['2CRV5P']]
        print('physical ranges',physical.min(axis=0),physical.max(axis=0),'median',np.nanmedian(hd[1].data['FLUX']),flush=True)
        return np.all((physical>[44,0])&(physical<[2093,2049]))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('names',nargs='+',choices=list(cases))
    for name in p.parse_args().names:
        if paused():break
        print('on chip',name,check(name),flush=True)
        time.sleep(18)
