"""Look for persistent NSC objects at optically positive orbit predictions."""
from decam_contrast import *
from skymapper import cone,file,get
from scipy.spatial import cKDTree
def candidates(q):
    d=q[(q.center0>3.8)|(q.peak0>5.)|(q.rms<.155)].copy()
    return d.sort_values(['p','peak0'],ascending=[False,False])
def sql(d,radius=.008):
    terms=[cone(r.ra,r.dec,radius,'ra','dec') for r in d.itertuples()]
    return ('SELECT id,ra,dec,mjd,deltamjd,ndet,rmag,rerr,rrms,imag,zmag,class_star,flags,asemi,bsemi FROM ext.nsc_dr2 WHERE ('+
        ' OR '.join(terms)+') AND ndet>1 AND deltamjd>2')
def fetch():
    q=pd.read_csv(bundle/'scores.csv')
    a=candidates(q)
    print('requesting',len(a),'targets',flush=True)
    for i in range(0,len(a),9):
        if (ROOT/'halt').exists() or (bundle/'stop').exists():return
        d=a.iloc[i:i+9]
        path=bundle/f'fixed-{i}.csv'
        query=sql(d)
        try:
            live=not file(query).exists()
            z=get(query)
            z.to_csv(path,index=False)
            print('field',i,len(z),flush=True)
            if len(z):print(neighbors(z,d)[['trial','p','center0','peak0','fixed','sepstar','rmag','deltamjd','ndet']].round(3).to_string(index=False),flush=True)
            if live:time.sleep(93)
        except Exception as exc:
            print(str(exc)[:160],flush=True)
            return
def neighbors(z,d):
    tree=cKDTree(vec(z.ra,z.dec))
    sep,j=tree.query(vec(d.ra,d.dec))
    h=z.iloc[j]
    return d.assign(sepstar=sep*AS,fixed=h.id.to_numpy(),rmag=h.rmag.to_numpy(),deltamjd=h.deltamjd.to_numpy(),ndet=h.ndet.to_numpy())
if __name__=='__main__':fetch()
