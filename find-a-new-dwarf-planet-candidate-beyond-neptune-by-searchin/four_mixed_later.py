"""Reproduce predictions and real-noise injections on a second DECam exposure."""
from four_mixed_pixels import load,saved,site,cols,Fit,vec,AS,norm,replay,pd,np,argparse,folder
def run(freeze=False):
    s,a,b=load('deepmix')
    name=saved/'deep-497730.csv'
    if freeze:
        w=folder(15850)/'031'
        h=pd.read_csv(w/'common.csv')
        e=h[h.expnum==497730].copy()
        for i,r in e.iterrows():
            f=w/r.ref/'pixel-497730.csv'
            if f.is_file():
                m=pd.read_csv(f).iloc[0]
                e.loc[i,'ccd']=m.chip
            else:assert (w/r.ref/'497730.miss').exists()
        e.to_csv(name,index=False)
    e=pd.read_csv(name)
    for x in e.itertuples():
        r=a[a.ref==x.ref].iloc[0]
        d=b[b.ref==x.ref].sort_values('mjd')
        g=Fit(d.mjd,site,d.ra,d.dec,.21,epoch=r.epoch,limits=(54500.,62000.)).solve(r[cols].to_numpy(float))
        assert abs(g.rms-r.rms)<.001
        rd,c,_=g.predict([x.mid],site)
        assert AS*norm(vec(*rd[0])-vec(x.ra0,x.dec0))<.004
        print('reference',x.ref,'r',r.r,'V',d.V.min(),d.V.max(),'hold',r.hold,'gap',x.gap,'ccd',x.ccd)
        if pd.notna(x.ccd):replay(497730,(d,g),'-'+x.ref)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    run(p.parse_args().freeze)
