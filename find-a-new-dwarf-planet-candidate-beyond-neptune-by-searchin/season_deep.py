"""Test a five-position association against repeated B1 exposures."""
from survey_b1 import nearby,folder,visits
from season_images import model
from known import intersections
from sky import norm,vec,AS
from identify import ident
import time,pandas as pd,numpy as np


def run():
    f,d=model('0069-99-26239')
    folder.mkdir(exist_ok=True,parents=True)
    e=visits(f,'test69-predictions.csv')
    meta=e.drop_duplicates('expnum').set_index('expnum')
    d['image_seeing']=d.expnum.map(meta.seeing)
    d['ratio']=d.fwhm/d.image_seeing
    d['axis_ratio']=d.asemi/d.bsemi
    print(d[['id','expnum','image_seeing','fwhm','ratio','axis_ratio','flags']].round(3).to_string(index=False))
    for start in [58723,58753]:
        label='test69-'+str(start)
        g=e[e.mid.between(start,start+3)].copy()
        print(label,'visits',len(g),'depth median',g.depth.median(),flush=True)
        try:nearby(g,f,label)
        except Exception as err:print('missing',str(err)[:120],flush=True)
    u=intersections(f.state,f.epoch)
    print('additional tracks',len(u),flush=True)
    print(u.head().round(5).to_string(index=False)[:700])
    for r in d.sort_values('ratio',ascending=False).itertuples():
        try:
            v=ident('test69-'+r.id,r.mjd,'W84',r.ra,r.dec,width=.016)
            print('field',r.id,v.get('n_second_pass'),str(v.get('data_second_pass'))[:450],flush=True)
        except Exception as err:
            print('field unavailable',r.id,str(err)[:80],flush=True)
            time.sleep(25)


if __name__=='__main__':run()
