"""Check NIRI sky orientation and target location using Gaia DR3."""
from groundfit import *
from scipy.spatial import cKDTree
ephem={'2009-06-24':(312.664663434,14.839784336),'2009-08-06':(311.805658358,14.846373816),'2011-08-16':(314.723211316,16.118807183)}
def solve(date,im,origin):
    g=np.genfromtxt(cache/('gaia'+date+'.csv'),delimiter=',',skip_header=1)
    ra,dec=ephem[date]
    t=(float(date[:4])-2015.4)
    sky=(g[:,1:3]-[ra,dec])*[3600*np.cos(np.deg2rad(dec)),3600]+np.nan_to_num(g[:,3:5])*t/1000
    b=ndi.gaussian_filter(im,1.5)
    y,x=np.where((b==ndi.maximum_filter(b,11))&(b>25))
    xy=np.array([(i,j) for i,j in zip(x,y) if 15<i<1009 and 15<j<1009])
    xy=xy[np.argsort(-b[xy[:,1],xy[:,0]])[:180]]-origin
    best=0
    for signx,signy in [(-1,1),(1,1),(-1,-1),(1,-1)]:
        q=sky/[signx*.1162,signy*.1162]
        d=(xy[:,None]-q[None,:]).reshape(-1,2)
        d=d[np.max(abs(d),axis=1)<130]
        count=cKDTree(d).query_ball_point(d,5,return_length=True)
        if count.max()<=best:continue
        best=count.max()
        v=d[count.argmax()]
        estimate=q+v
        A=np.column_stack((sky,np.ones(len(sky))))
        for tol in (8,5,3,2):
            dist,ind=cKDTree(xy).query(estimate)
            m=dist<tol
            C=np.linalg.lstsq(A[m],xy[ind[m]],rcond=None)[0]
            estimate=A@C
        result=(C,m.sum(),np.median(dist[m]))
    return result
if __name__=='__main__':
    for key,rs in groups().items():
        if key[1]!='J':continue
        a,p,tr=align(key,rs)
        c,n,err=solve(key[0],a[0],p[0])
        print(key,c,n,err)
        drift=np.array([{'2009-06-24':-2.409,'2009-08-06':-3.190,'2011-08-16':-3.094}[key[0]],{'2009-06-24':.836,'2009-08-06':-.782,'2011-08-16':-1.036}[key[0]]])
        dt=np.array([(datetime.fromisoformat(r['ut_datetime'])-datetime.fromisoformat(rs[0]['ut_datetime'])).total_seconds()/3600 for r in rs])
        y,x=np.mgrid[-15:16,-15:16]
        predicted=p+c[-1]+dt[:,None]*(drift@c[:2])[None,:]
        stack=np.median([ndi.map_coordinates(im,[y+v,x+u],order=1) for im,(u,v) in zip(a,predicted)],axis=0)
        print('motion',predicted[-1]-p[-1]-c[-1],maxima(stack,3))
