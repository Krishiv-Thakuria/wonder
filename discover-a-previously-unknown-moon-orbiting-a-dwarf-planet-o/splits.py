"""Inspect the selected Gonggong track across exposure splits."""
from exterior import *
U=np.array([[.87318261,.28696771,.36474323,.08607394,.50542494,.0679314]])
def split():
    per=[]
    for key,rs in group(['2007OR10']).items():
        if rs[0]['proposal_id'] not in ('15207','15500'):continue
        f,pars,cd=register(rs)
        filters=np.array([r['filters']=='F350LP' for r in rs])
        t=np.mean([r['t_min']+r['t_exptime']/172800 for r in rs])
        scale=f[:,dist<4].sum(axis=1)
        per.append((f/scale[:,None,None],cd,filters,t))
    t=np.array([a[-1] for a in per])
    xy=paths(U,t)[0][0]
    for mode in ('white','color','early','late','mean'):
        stamps=[]
        for a,cd,m,_ in per:
            half=np.arange(len(a))<len(a)//2
            if mode=='mean':im=np.sort(a,axis=0)[2:-2].mean(axis=0)
            else:im=np.median(a[dict(white=m,color=~m,early=half,late=~half)[mode]],axis=0)
            stamps.append(im)
        z=[]
        for i,(a,cd,m,_) in enumerate(per):
            u,v=np.linalg.solve(cd,xy[i])
            img=score(stamps[i]-np.median(np.delete(stamps,i,axis=0),axis=0))
            z.append(ndi.map_coordinates(img,[[k+v],[k+u]],order=1)[0])
        print(mode,np.round(z,2))
if __name__=='__main__':split()
