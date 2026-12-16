"""Blind recovery threshold of the dense K2 search in a local image patch."""
from k2_dense import *
from scipy.spatial import cKDTree
def test(save=False):
    paths=[p for p in visits() if int(p.stem) not in [1618,1627,1635,1644]]
    f=Field(paths=paths,rect=np.s_[148:404,396:652],curve=spline())
    assert len(f.t)==91
    grid=bank(f)
    ref=coords(f,hypotheses(),spline())[f.id,0]
    print('grid',len(grid),'reference location',ref,flush=True)
    xy,rate,rho,states=f.plants(nx=14,ny=14,seed=49231)
    rate=np.select([rate==4.,rate==16.,rate==32.,rate==64.],[6.,11.,14.,20.],default=rate)
    anchor=xy[f.id]
    true=np.c_[anchor,rho,rate]
    a=pd.DataFrame(true,columns=['x','y','rho','rate'])
    for addition in ['original','injected']:
        if addition=='injected':f.a=f.inject(xy,rate)
        data,diag=prepare(f,16)
        b,k=stack(f,data,grid,side=128)
        result=peaks(b,k,grid,4.5)
        d,ids=cKDTree(result[['x','y']].to_numpy()).query(anchor)
        rscore=result.score.to_numpy()[ids]
        a[addition]=np.where(d<1.75,rscore,0)
        print(addition,'closest to target')
        print(result.assign(gap=norm(result[['x','y']].to_numpy()-ref)).nsmallest(2,'gap').round(3).to_string(index=False))
        print('highest',result.head(4).round(3).to_string(index=False),flush=True)
        if save:result.to_csv(lead/(addition+'-91.csv'),index=False)
    a['n']=1
    a['recovered']=a.injected>5.5
    a['raw']=a.original>5.5
    a['strong']=a.injected>7.
    print(a.groupby('rate')[['n','raw','recovered','strong']].sum(),flush=True)
    if save:a.to_csv(lead/'sensitivity-91.csv',index=False)
if __name__=='__main__':test('--save' in sys.argv)
