from gemtest import *
def split(key,rs):
    target,lib,flux,blank=inputs(key,rs)
    P,H,scale,vec=projection(lib,flux,blank)
    h=H/scale[:,None,None]
    response=np.einsum('jk,jik->ji',target[:,inner]/scale[:,None],h)
    power=(h*h).sum(axis=2)
    a=response.sum(axis=0)/np.sqrt(power.sum(axis=0))
    best=a.argmax()
    print(key,'best',vec[best],a[best])
    print('individual',np.round(response[:,best]/np.sqrt(power[:,best]),2))
    for s in [np.arange(6),np.arange(6,12),np.arange(0,12,2),np.arange(1,12,2),*np.arange(12).reshape(4,3)]:
        g=response[s].sum(axis=0)/np.sqrt(power[s].sum(axis=0))
        i=g.argmax()
        print(s,'same',round(g[best],2),'max',round(g[i],2),np.round(vec[i],2))
if __name__=='__main__':
    for key,rs in groups().items():
        if key[1]=='J' and key[0].startswith('2009'):split(key,rs)
