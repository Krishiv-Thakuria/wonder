"""Test the fixed 2013 + 2014 fits in PS1 without optimizing on PS1."""
from decam_pansearch import *
from decam_newseason import sample as joint
def projected(d,x,directory=saved):
    fits=pd.read_csv(directory/'stripfits.csv')
    rows=pd.read_csv(directory/'strip.csv').set_index('id')
    t=np.array([a.t for a in x])
    out=[]
    for j,r in fits[(fits.e<1)&(fits.rms<=.145)].iterrows():
        a=rows.loc[r.id]
        y=joint(d,a)
        f=Fit(y.mjd,'W84',y.ra,y.dec,.12,epoch=r.epoch,limits=(56300.,57000.))
        f.state=r[cols].to_numpy(float)
        v=f.evaluate(f.state,tdb(t),observer(t,'F51'))[0]
        out.append(v)
    return fits[(fits.e<1)&(fits.rms<=.145)].copy(),np.array(out)
def measure_prior(d,x,controls=64):
    fits,v=projected(d,x)
    rng=np.random.default_rng(1999)
    phi=rng.uniform(0,2*np.pi,controls)
    shifts=rng.uniform(6,18,controls)[:,None]*np.c_[np.cos(phi),np.sin(phi)]
    shifts=np.r_[[[0.,0.]],shifts]
    vals=np.zeros((len(shifts),len(v),len(x)))
    for i,f in enumerate(x):
        ray=v[:,i]
        dv=np.einsum('kj,njl->knl',shifts,basis(ray)[:,:2])/AS
        pos=np.column_stack(lonlat((ray+dv).reshape(-1,3)))
        uv=f.w.all_world2pix(pos,0,quiet=True)
        vals[:,:,i]=sample(f,uv).reshape(vals.shape[:2])
    score,count=aggregate(vals.reshape(-1,len(x)),x)
    score=score.reshape(vals.shape[:2])
    count=count.reshape(vals.shape[:2])
    fits['score']=score[0]
    fits['n']=count[0]
    print('fixed',len(fits),'tested',sum(np.isfinite(score[0])),'controls above max',sum(score[1:].max(axis=1)>=score[0].max()),'of',len(shifts)-1)
    print(fits.nlargest(6,'score')[['id','rms','r','inc','q','score','n']].round(4).to_string(index=False))
    print('top values',np.round(vals[0,score[0].argmax()],3),flush=True)
    return fits,v,vals
if __name__=='__main__':
    d=verify()
    x=[a for a in images(where) if .5<a.ksum<1.5]
    if x:measure_prior(d,x)
