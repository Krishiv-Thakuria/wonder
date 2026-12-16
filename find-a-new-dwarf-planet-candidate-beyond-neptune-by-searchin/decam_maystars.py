"""Measure and remove relative registration shifts between May science frames."""
from decam_maymotion import *
def offsets(folder):
    q=forecast().sort_values('mid')
    a=pd.read_csv(folder/'standards.csv')
    gap=cKDTree(vec(a.ra,a.dec)).query(vec(a.ra,a.dec),k=2)[0][:,1]*AS
    stars=a[(a.deltamjd>250)&(a.ndet>=10)&(a.rrms<.14)&(a.rerr<.04)&(a.class_star>.6)&(gap>2.1)&a.rmag.between(16.8,21.)]
    ras=stars[['ra','dec']].to_numpy()
    plan=pd.read_csv(folder/'plan.csv').set_index('expnum')
    rows=[]
    for num in q.expnum:
        s=next(chips(num,folder))
        u=pixels(s,ras)
        width=plan.loc[num].fwhm/.263/2.355
        for j,(x,y) in enumerate(u):
            if not (11<x<s.im.shape[1]-11 and 11<y<s.im.shape[0]-11):continue
            dy,dx=np.mgrid[-8:9,-8:9]
            h=dx+round(x);l=dy+round(y)
            z=s.im[l,h].ravel()
            if not np.isfinite(z).all():continue
            g=np.c_[h.ravel()-x,l.ravel()-y]
            b=np.c_[np.ones(len(g)),g]
            def error(delta):
                c=np.c_[b,np.exp(-.5*(norm(g-delta)/width)**2)]
                return z-c@np.linalg.lstsq(c,z,rcond=None)[0]
            sol=least_squares(error,np.zeros(2),bounds=(-2.,2.))
            rd=s.w.all_pix2world((sol.x+u[j]+s.offset)[None],0)[0]
            v=(rd-ras[j])*3600*[np.cos(np.deg2rad(ras[j,1])),1.]
            rows.append(dict(star=j,num=num,dx=v[0],dy=v[1]))
    m=pd.DataFrame(rows)
    v=m[~m.star.isin(m.groupby('star').size().loc[lambda x:x<4].index)]
    a=v.pivot(index='star',columns='num',values='dx')
    b=v.pivot(index='star',columns='num',values='dy')
    arr=np.stack([a.to_numpy(),b.to_numpy()],axis=-1)
    diff=arr[:,-1]-arr[:,0]
    corrected=arr-arr.mean(axis=1,keepdims=True)
    print('common',len(diff),'first to last median',np.median(diff,axis=0),'scatter',np.array([mad(z) for z in diff.T]))
    d=np.median(corrected,axis=0)
    print('relative correction',d)
    return d
if __name__=='__main__':analyze(directory,offsets(directory))
