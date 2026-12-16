"""Rank coherent motion recorded on at least three exposures for adjacent-night searches."""
from decam_colorcheck import *
def select_rates(fields,ex):
    x,b,m=inputs(fields,ex)
    y=b[(b.sig>=2.6)&(b.ndet>=3)&(b.smooth<3.)&(b.loss<2.2)].sort_values('sig',ascending=False)
    cat=Catalog()
    q=screen(m,set(y.id),cat)
    a=y.merge(q,on='id')
    a=a[~(a.worst<1.5)].copy()
    def check(key):
        p=work/'prior'/(key+'.csv')
        if p.exists():return pd.read_csv(p).gap.max()
        return np.nan
    a['jpl']=a.id.map(check)
    a=a[~(a.jpl<1.5)]
    print(len(b),'prescreened',len(y),'nominal matches',sum(q.worst<1.5),'still open',len(a),flush=True)
    print(a[['id','mjd','V','ndet','span','vx','vy','sig','smooth','lo','hi','rough','jpl']].head(16).round(3).to_string(index=False))
    return a,m
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('fields',type=int,nargs='+')
    a,m=select_rates(p.parse_args().fields,all_visits())
    a.to_csv(work/'strong.csv',index=False)
