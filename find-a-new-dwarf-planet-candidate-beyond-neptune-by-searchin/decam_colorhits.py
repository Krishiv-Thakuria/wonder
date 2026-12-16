"""Check every unshifted fourth-visit match to a three-season color seed on the exposure table."""
from decam_colortest import *
def setup(w):
    h=pd.read_csv(w/'hits.csv')
    y=h[h.control==0]
    if not len(y):return
    s=pd.read_csv(w/'seeds.csv.gz')
    p=w/'follow'
    p.mkdir(exist_ok=True)
    a=s.loc[y.trial].copy()
    a['trial']=a.index
    a['id']=y.id.to_numpy()
    a['ids']=a.ids+' '+a.id
    a.to_csv(p/'four.csv',index=False)
    x=pd.read_csv(w/'positions.csv.gz')
    x=x[x.id.isin(set(' '.join(a.ids).split()))]
    x.to_csv(p/'positions.csv.gz',index=False)
    print(len(a),'matches',x.id.nunique(),'groups',x.ndet.sum(),'positions',flush=True)
    return p,x
def evaluate(i):
    w=work/f'{i:03d}'
    expr=setup(w)
    if expr is None:return
    p,x=expr
    if len(x)>155:raise ValueError('split')
    b=measure(x,p)
    if b is None:return
    q,m=run(p,all_visits())
    q.to_csv(p/'tests.csv',index=False)
    m.to_csv(p/'motions.csv',index=False)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('field',type=int)
    evaluate(p.parse_args().field)
