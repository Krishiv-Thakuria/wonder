"""Compare the September 18 position forecast with August 2009 and Webb."""
from solar_refit import *
from historical import propagate
jd=2459840.774
dist=38.82298*AU
delta=(jd-2459920.098)*86400-(dist-D1)/299792.458
mat=axes(331.24567,22.03284)@basis.T
def solar(path):
    a=np.atleast_2d(np.loadtxt(path))
    a=a[(a[:,8]<.1)&(a[:,9]>0)]
    pos=np.array([simulate(v[4:8],v[3],delta,mat,dist,offset=v[12:14]) for v in a])
    print('solar',len(a),'September separation',np.percentile(norm(pos),[0,5,50,95,100]))
    for cut in [300,500,800,1200]:
        print('Aug below',cut,sum(norm(a[:,10:12])<cut),'also September <250',sum((norm(pos)<250)&(norm(a[:,10:12])<cut)))
    print('closest September',pos[norm(pos).argmin()],a[norm(pos).argmin()])
def bound():
    for ecc in [0.,.4]:
        a=np.load(f'orbit{ecc}.npz')['models']
        june=propagate(a,2455007.056,37.554084,312.66438,14.83988)
        aug=propagate(a,2455049.964,37.302509,311.80523,14.84627)
        sep=propagate(a,jd,dist/AU,331.24567,22.03284)
        for r in [150,200,250]:
            q=(norm(june-[-53,-229])<100)&(norm(aug)<150)&(norm(sep)<r)
            print(ecc,'June within 100, Aug <150, Sep <',r,'count',q.sum())
            if r==150 and q.any():
                j=np.argmin(np.where(q,a[:,0]**2+norm(a[:,5:7]*MAS/D1-[-24,-241])**2+norm(june-[-53,-229])**2,np.inf))
                print('example',a[j],june[j],aug[j],sep[j])
def screen():
    for sign in [-1,1]:
        a=np.load(f'hyp{sign}.npz')['models']
        vals=[]
        for m in np.array_split(a,max(1,len(a)//40000)):
            r=np.c_[m[:,12:14]*vec(D1+m[:,2])/MAS,m[:,2]]
            v=m[:,4:7]/1000
            gm=m[:,1]
            A=1/(norm(v)**2/gm-2/norm(r))
            e=1+m[:,7]/A
            p=propagate_hyp(r,v,gm,A,e,delta)@mat.T
            vals.append(p[:,:2]*vec(MAS/(dist+p[:,2])))
        pos=np.concatenate(vals)
        j,u,s=norm(a[:,8:10]),norm(a[:,10:12]),norm(pos)
        for t in [300,400,500,750,1000,1500,2500]:
            ok=(j<t)&(u<t)
            print('direction',sign,'both 2009 below',t,'N',ok.sum(),'Sep<250',sum(ok&(s<250)),'min Sep',np.min(s[ok],initial=np.inf))
        cost=np.maximum(np.maximum(j,u)/500,s/250)
        k=cost.argmin()
        print('smallest max scaled extent',cost[k],a[k],pos[k])
if __name__=='__main__':
    if sys.argv[1]=='screen':screen()
    elif sys.argv[1]=='bound':bound()
    else:solar(sys.argv[1])
