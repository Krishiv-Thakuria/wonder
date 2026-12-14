"""Search for fast trails through the second bright B1 hypothesis."""
import pandas as pd
from survey_b1 import nearby,folder,visits
from season_images import model
from season_motion import close_track


def run():
    f,d=model('0069-302-47984')
    folder.mkdir(exist_ok=True,parents=True)
    e=visits(f,'other69-predictions.csv')
    for start in [58723,58753]:
        g=e[e.mid.between(start,start+3)].copy()
        label='other69-'+str(start)
        nearby(g,f,label)
        z=pd.read_csv(folder/(label+'-object.csv.gz'))
        for id in d[d.mjd.between(start,start+3)].id:
            if id not in z.id.values:continue
            hit=close_track(z,id)
            if hit is not None:hit.to_csv(folder/('fast-'+id+'.csv'),index=False)


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--frozen',action='store_true')
    if p.parse_args().frozen:
        close_track(pd.read_csv('measurements/fast55.csv'),'107253_20193')
    else:run()
