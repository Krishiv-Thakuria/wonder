"""Freeze orbital offsets on the original 15 dates and test the next 32 untouched nights."""
from ztf_paths import *
from sky import norm
from ztf_pixels import profile,center,stack,displacements

def evaluate(k=70,limit=47):
    prepare(k,False)
    plan=pd.read_csv(folder/f'case{k}.csv').head(limit)
    train=pd.read_csv(saved/f'irsa-{k}-plan.csv')
    offset=pd.read_csv(saved/f'irsa-{k}-offsets.csv')
    assert len(train)==15 and len(plan)==plan.date.nunique()==limit
    assert list(train.pid)==list(plan.pid[:15])
    sh=offset[['east','north']].to_numpy()
    shift=displacements(k,plan)
    assert shift.shape[1]==offset.npaths.iloc[0]
    records=[]
    frames=[]
    for i,r in enumerate(plan.itertuples()):
        if (ROOT/'halt').exists() or (folder/'stop').exists():return
        func,item=profile(r)
        records.append(item)
        frames.append(func(sh[:,None,:]+shift[i][None,:,:]))
    a=pd.DataFrame(records)
    raw=np.stack(frames)
    wt=np.clip(a.expected.values,1.,12.)
    s=stack(raw[:15],wt[:15])
    assert np.allclose(s.max(axis=1),offset.best)
    result=pd.DataFrame(dict(east=sh[:,0],north=sh[:,1]))
    order=np.argsort(train.mjd.values)
    for tag,j in [('all',order),('even',order[::2]),('odd',order[1::2]),('fixed',None)]:
        choose=np.argmax(stack(raw[j],wt[j]),axis=1) if j is not None else np.zeros(len(sh),int)
        scores=raw[15:,np.arange(len(sh)),choose]
        result[tag]=np.einsum('ij,i->j',scores.clip(-4.5,4.5),wt[15:])/norm(wt[15:])
        a[tag]=raw[:,0,choose[0]]
        a[tag+'_dx']=shift[:,choose[0],0]
        a[tag+'_dy']=shift[:,choose[0],1]
        print(tag,'chosen',choose[0],'positive',sum(a[tag][15:]>0),'test',round(center(result[tag].values)[0],3),flush=True)
    dest=saved/f'irsa-{k}-new'
    a.to_csv(str(dest)+'-measured.csv',index=False)
    result.to_csv(str(dest)+'-offsets.csv',index=False)
    plan.to_csv(str(dest)+'-plan.csv',index=False)

def replay(k=70):
    a,r,p=[pd.read_csv(saved/f'irsa-{k}-new-{s}.csv') for s in ['measured','offsets','plan']]
    assert (p.pid==a.pid).all() and len(p)==p.date.nunique()
    print('first',15,'additional',len(a)-15,'distinct',p.date.nunique())
    for tag in ['all','even','odd','fixed']:
        z=a.iloc[15:]
        wt=np.clip(z.expected.values,1.,12.)
        assert abs(r[tag].iloc[0]-np.dot(z[tag].clip(-4.5,4.5),wt)/norm(wt))<1.e-6
        x=center(r[tag].values)
        print(tag,'score',round(x[0],3),'exceed',sum(x[1:]>=x[0]))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--pixels',action='store_true')
    a=p.parse_args()
    if a.pixels:evaluate()
    replay()
