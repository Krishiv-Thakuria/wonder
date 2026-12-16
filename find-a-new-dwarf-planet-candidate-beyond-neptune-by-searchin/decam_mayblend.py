"""Compare the pre-existing PS1-derived May forecast with the separate June source."""
from decam_maylocal import *
from scipy.optimize import least_squares
from sky import lonlat
def region(num,ref,folder):
    x=pd.read_csv(folder/'detail'/'measure.csv.gz')
    star=x[(x.objectid=='143487_12105')&(x.mjd>56440)]
    assert len(star)==2
    fixed=star[['ra','dec']].mean().to_numpy()
    q=forecast().set_index('expnum').loc[num]
    coords=np.array([[q[k+'ra'],q[k+'dec']] for k in labels])
    s=next(chips(num,folder))
    loc=pixels(s,coords)
    target=loc[-1]
    still=pixels(s,fixed[None])[0]
    t=pd.read_csv(folder/'plan.csv').set_index('expnum').loc[num]
    width=t.fwhm/.263/2.355
    template=warp(s,list(chips(ref,folder)))
    r=response(s,template,width,loc)
    print('x y pixels',target,still,'distance',norm(target-still)*.263,flush=True)
    return s,r,target,still
def resolve(num,ref,folder=directory):
    s,r,target,still=region(num,ref,folder)
    x,y=np.indices(s.im.shape)[::-1]
    d=np.hypot(x-target[0],y-target[1])
    noise=mad(r.im[(d>10)&(d<24)&r.valid])
    print('local scatter',noise,'width',r.width)
    records=[]
    for radius in [7,10,13]:
        good=(d<=radius)&r.valid
        assert good.sum()>130
        obs=r.im[good]
        g=np.c_[x[good],y[good]]
        b=np.c_[np.ones(len(obs)),g-target]
        def linear(points,width=r.width):
            col=[np.exp(-.5*(norm(g-p)/width)**2)/(2*np.pi*width**2) for p in points]
            h=np.column_stack([b]+col)
            fit=np.linalg.lstsq(h,obs,rcond=None)[0]
            flux=fit[3:]
            residual=(h@fit-obs)/noise
            return flux,residual,noise*np.sqrt(np.linalg.inv(h.T@h).diagonal()[3:])
        def adjust(x):return linear([x])[1]
        free=least_squares(adjust,(target+still)/2,bounds=(target-5,target+5))
        width=least_squares(lambda u:linear([u[:2]],u[2])[1],np.r_[free.x,r.width],bounds=(np.r_[target-5,.7],np.r_[target+5,3.8]))
        print('radius',radius,'free center',free.x.round(3),'offset to peak, fixed arcsec',np.round([norm(free.x-p)*.263 for p in [target,still]],3),'width px',round(width.x[2],3))
        empty=linear([])[1]
        for label,points in [('peak',[target]),('fixed',[still]),('both',[target,still]),('free',[free.x])]:
            flux,res,err=linear(points)
            gain=empty@empty-res@res
            record=dict(num=num,ref=ref,radius=radius,model=label,gain=gain,first=flux[0],err=err[0],second=flux[-1] if len(flux)>1 else np.nan,
                fit_x=free.x[0],fit_y=free.x[1],peakgap=norm(free.x-target)*.263,fixedgap=norm(free.x-still)*.263,width=width.x[2])
            records.append(record)
        print(pd.DataFrame(records[-4:])[['model','gain','first','err','second']].round(2).to_string(index=False))
    return pd.DataFrame(records)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--num',type=int,default=204186)
    parser.add_argument('--ref',type=int,default=853840)
    args=parser.parse_args()
    resolve(args.num,args.ref)
