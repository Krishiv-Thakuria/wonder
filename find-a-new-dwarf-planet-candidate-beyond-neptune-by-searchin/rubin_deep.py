"""Use the earlier DECam orbit to test previously unused dates in VST, MPC and NSC."""
from rubin_retrace import *
from vst_measure import extract as aperture
from known import intersections,Catalog

def vst(a,g,name):
    plan=pd.read_csv(base/'earlier.csv')
    plan=plan[plan.name==name]
    if not len(plan):return pd.DataFrame()
    t=plan.mjd.to_numpy()
    pos,c,_=g.predict(t,site)
    rows=[]
    for j,row in enumerate(plan.itertuples()):
        if not available(a.loc[row.tile]):continue
        x,sha=aperture(a,row.tile)
        delta=AS*norm(vec(x.ra,x.dec)-vec(*pos[j]))
        b=x.iloc[np.argsort(delta)[:4]].copy()
        b['sep']=delta[b.index]
        b['sha']=sha
        b['dp_id']=row.dp_id
        b['ra0'],b['dec0']=pos[j]
        b['sigma']=np.sqrt(np.linalg.eigvalsh(c[j])[-1])
        rows.append(b)
    if not rows:return pd.DataFrame()
    z=pd.concat(rows,ignore_index=True)
    print('VST',name,z.groupby('tile').head(1)[['id','band','mjd','mag','err','sep','sigma']].round(3).to_string(index=False),flush=True)
    return z

def votes(name,allrows=False):
    d=cached(name)
    order=predict(name,d)
    if not order:return
    n,l,worst,j,g,y=order[0]
    print('earlier fit span',g.t.max()-g.t.min(),'elements',elements(g.state),flush=True)
    f=name.replace(' ','_')
    cat=Catalog()
    for u in y.itertuples():print(u.expnum,cat.near(u.mid,'W84',u.ra,u.dec,2),flush=True)
    z=vst(survey(),g,name)
    if len(z):z.to_csv(home/(f+'-vst.csv'),index=False)
    if allrows:
        a=intersections(g.state,g.epoch)
        print('ITF',len(a),a.sort_values('sep').head(8).to_string(index=False),flush=True)
        a.to_csv(home/(f+'-intersections.csv'),index=False)
    y.to_csv(home/(f+'-best.csv'),index=False)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('name',nargs='?',default='2025 NB192')
    p.add_argument('--allrows',action='store_true')
    a=p.parse_args()
    votes(a.name,a.allrows)
