"""Test broadening of stellar images during a possible 16-minute dip."""
from products import C,filenames
from field import pixels,neighbors,target,coords
from controls import RESULT,plt,TEAL,ORANGE,INK
from scan import mad
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
from scipy.optimize import least_squares
import pandas as pd

TIC=766185507
SEC=96


def matches():
    # Pick nearest eight bright targets on this detector by sky position.
    s=pd.read_csv(C/'s96.csv',comment='#')
    s=s[(s.Camera==4)&(s.CCD==4)&s.Tmag.between(7.5,10)].copy()
    s['sep']=np.hypot((s.RA-104.09726)*np.cos(np.deg2rad(-56.09466)),s.Dec+56.09466)
    return s.nsmallest(8,'sep')


def stamp(tic):
    return pixels({'product':filenames(SEC)[tic]})


def check(tic):
    with fits.open(stamp(tic)) as h:
        d=h[1].data
        z=d['FLUX'].astype(float)
        ap=(h[2].data.astype(int)&2)>0
        cad=d['CADENCENO'].astype(int)
        ok=(d['QUALITY']==0)&np.isfinite(z).all(axis=(1,2))
        w=WCS(h[2].header,naxis=2)
    # Align observations by spacecraft cadence, not corrected sky time.
    i=np.flatnonzero(cad==1948061)[0]
    if not ok[i-20:i+28].all():return dict(tic=tic,invalid=int((~ok[i-20:i+28]).sum())),None
    typical=np.median(z[ok],axis=0)
    iy,ix=np.indices(ap.shape)
    y,x=np.unravel_index(typical.argmax(),ap.shape)
    radius=np.hypot(ix-x,iy-y)
    flux=z[:,radius<=4]
    total=flux.sum(axis=1)
    with np.errstate(divide='ignore',invalid='ignore'):
        sharp=(flux**2).sum(axis=1)/total**2
    def loss(a,j=i):
        return .5*(a[j-20:j-4].mean(axis=0)+a[j+12:j+28].mean(axis=0))-a[j:j+8].mean(axis=0)
    # Use non-overlapping 96 minute comparisons at the same sector cadence.
    js=[j for j in range(20,len(z)-27,48) if abs(j-i)>=48 and ok[j-20:j+28].all()
                    and cad[j+27]-cad[j-20]==47]
    def stats(a):
        values=np.array([loss(a,j) for j in js])
        return loss(a),mad(values),int((values>=loss(a)).sum())
    a,sa,na=stats(sharp)
    b,sb,nb=stats(total)
    change=loss(z)
    row=dict(tic=tic,invalid=0,controls=len(js),aperture=change[ap].sum(),core=change.ravel()[typical.ravel().argsort()[-2:]].sum(),
             entire=change.sum(),wide=b,wide_mad=sb,sharpness_drop=a/np.median(sharp[ok]),
             sharpness_score=a/sa,sharpness_exceed=na,wide_score=b/sb)
    q=ok&(abs(cad-cad[i]-3.5)<52)
    scaled=(sharp[q]/np.median(sharp[i-20:i+28])-1)*100
    shape=z[:,radius<=2]/total[:,None]
    inst=(cad,ok,sharp,z[:,ap].sum(axis=1),np.column_stack([d['POS_CORR1'],d['POS_CORR2']]).astype(float),i,shape)
    return row,(typical,change,w,ap,(cad[q]-cad[i]-3.5)*2,scaled,inst)


def run():
    obs=[TIC,*matches().TICID.tolist()]
    table=[]
    curves=[]
    for tic in obs:
        row,c=check(tic)
        curves.append(c)
        table.append(row)
    d=pd.DataFrame(table)
    print(d.round(4).to_string(index=False))
    correct(curves)
    return d,curves


def plot(d,curves):
    d.to_csv(RESULT/'focus.csv',index=False,float_format='%.10g')
    fig=plt.figure(figsize=(12.4,5.3),dpi=145)
    fig.text(.04,.898,'A dip shared by distant stars',fontsize=22,weight='bold',color=INK)
    fig.text(.04,.819,'TESS sector 96    /    Images spread out at the same time across detector 4 of camera 4.',fontsize=12,color=INK)
    typical,change,w,ap,t,v,_=curves[0]
    left=fig.add_axes([.045,.197,.26,.525])
    left.imshow(change,cmap='RdBu_r',origin='lower',vmin=-115,vmax=115)
    left.contour(ap.astype(float),levels=[.5],colors=INK,linewidths=1.2)
    src=target(TIC,SEC)
    nb=neighbors(src)
    xx,yy=w.world_to_pixel_values(*coords(nb,3933.09943))
    wd=(nb.Source==str(src.GaiaEDR3)).to_numpy()
    assert wd.sum()==1
    left.scatter(xx[wd],yy[wd],marker='+',color='#019b72',lw=2.2,s=145)
    left.scatter(xx[0],yy[0],facecolors='none',edgecolors=INK,lw=1.7,s=135)
    left.set(xticks=[],yticks=[])
    left.set_title('TIC 766185507   /   16 minutes',color=INK)
    ax=fig.add_axes([.406,.238,.55,.452])
    ax.axvspan(-8,8,color='#ffe7be',alpha=.74)
    for i,c in enumerate(curves):
        if i<2 or c is None:continue
        ax.plot(*c[4:6],color='#809fb3',alpha=.66,lw=1,label='Separate comparison fields' if i==2 else None)
    ax.plot(t,v,color=TEAL,lw=2,label='Candidate field')
    ax.set(ylabel='Image concentration change (%)',xlabel='Minutes from dip center',xlim=(-70,70))
    ax.spines[['right','top']].set_visible(False)
    ax.legend(loc='lower right',frameon=False,fontsize=9)
    fig.text(.043,.087,'Red loses light. Blue gains it.',fontsize=10,color=INK)
    fig.text(.043,.036,'The outline marks the aperture. The cross marks the white dwarf and the circle marks the bright neighbor.',fontsize=10,color=INK)
    fig.savefig(RESULT/'focus.png')


def correct(curves):
    cad,ok,_,sap,pos,i,_=curves[0][-1]
    ok=ok&np.isfinite(pos).all(axis=1)
    others=[]
    shapes=[]
    for c in curves[2:]:
        if c is None:continue
        num,good,sharp,*_=c[-1]
        assert np.array_equal(num,cad)
        ok&=good
        shapes.append(c[-1][-1])
        others.append(sharp/np.median(sharp[good]))
    ensemble=np.median(others,axis=0)
    rows=[]
    for radius in (720,1440,2880):
        train=(abs(cad-cad[i])<radius)&ok
        train[i-20:i+28]=False
        vals=np.column_stack([pos,ensemble])
        x,y,s=((vals-vals[train].mean(axis=0))/vals[train].std(axis=0)).T
        A=np.column_stack([np.ones(len(x)),(cad-cad[i])/radius,x,y,x*x,y*y,x*y,s])
        def drop(v,j):
            return .5*(v[j-20:j-4].mean()+v[j+12:j+28].mean())-v[j:j+8].mean()
        null=[j for j in range(20,len(ok)-27,48) if train[j-20:j+28].all()]
        for cols in (7,8):
            X=A[train,:cols]
            b0=np.linalg.lstsq(X,sap[train],rcond=None)[0]
            b=least_squares(lambda b:X@b-sap[train],b0,loss='soft_l1',
                    f_scale=mad(X@b0-sap[train])).x
            residual=sap-A[:,2:cols]@b[2:]
            other=np.array([drop(residual,j) for j in null])
            rows.append(dict(days=radius/720,comparison=cols==8,training=train.sum(),controls=len(null),
                        loss=drop(residual,i),rms=np.std(other,ddof=1),exceed=(other>=drop(residual,i)).sum()))
    # Also test whether a regularized model of the remote comparison
    # pixels alone predicts the residual, leaving entire windows out.
    B=np.column_stack(shapes)
    valid=ok&np.isfinite(B).all(axis=1)
    use=valid&(abs(cad-cad[i])<2880)
    starts=[j for j in range(20,len(cad)-27,48) if abs(j-i)>=48 and use[j-20:j+28].all()]
    def test(j,alpha):
        train=use.copy()
        train[i-20:i+28]=False
        train[j-20:j+28]=False
        X=(B-B[train].mean(axis=0))/B[train].std(axis=0)
        A=np.column_stack([np.ones(len(cad)),(cad-cad[i])/2880,X])
        R=A[train]
        reg=np.eye(R.shape[1])*alpha
        reg[:2,:2]=0.
        b=np.linalg.solve(R.T@R+reg,R.T@sap[train])
        return drop(sap-A[:,2:]@b[2:],j)
    results=[]
    for alpha in (1,10,100,1000):
        loss=test(i,alpha)
        placebo=np.array([test(j,alpha) for j in starts])
        results.append(dict(alpha=alpha,controls=len(starts),loss=loss,
                 rms=placebo.std(ddof=1),exceed=(placebo>=loss).sum()))
    v=pd.DataFrame(results)
    print(v.round(3).to_string(index=False))
    v.to_csv(RESULT/'focus_remote.csv',index=False,float_format='%.10g')
    z=pd.DataFrame(rows)
    print(z.round(3).to_string(index=False))
    z.to_csv(RESULT/'focus_response.csv',index=False,float_format='%.10g')


if __name__=='__main__':plot(*run())
