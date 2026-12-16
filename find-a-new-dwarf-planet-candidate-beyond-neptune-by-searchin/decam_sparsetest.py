"""Test all proposed four-group associations in sparse fields with the original exposures."""
from decam_colortest import *
from decam_colorhits import setup
from decam_colorsparse import folder
def inspect(i,ex):
    w=folder/f'{i:03d}'
    if (w/'four.csv').exists() and not (w/'tests.csv').exists():
        a=pd.read_csv(w/'four.csv')
        d=pd.read_csv(w/'positions.csv.gz')
        b=d[d.id.isin(set(' '.join(a.ids).split()))]
        if len(b)>156:raise ValueError('split')
        m=measure(b,w)
        if m is None:return
        q,y=run(w,ex)
        q.to_csv(w/'tests.csv',index=False)
        y.to_csv(w/'motions.csv',index=False)
    if (w/'hits.csv').exists() and not (w/'follow'/'tests.csv').exists():
        h=setup(w)
        if h is not None:
            p,b=h
            if len(b)>156:raise ValueError('split')
            m=measure(b,p)
            if m is None:return
            q,y=run(p,ex)
            q.to_csv(p/'tests.csv',index=False)
            y.to_csv(p/'motions.csv',index=False)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('fields',nargs='+',type=int)
    ex=all_visits()
    for i in ap.parse_args().fields:inspect(i,ex)
