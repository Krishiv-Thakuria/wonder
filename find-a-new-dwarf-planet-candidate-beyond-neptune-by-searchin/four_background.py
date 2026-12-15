"""Measure independent filters at the endpoints of apparent distant orbits."""
from four_years import *
from stripe_deep import analyze
def test(group,tile,k):
    folder=base/group/f'{tile:03d}'
    d=pd.read_csv(folder/'positions.csv')
    r=pd.read_csv(folder/'orbits.csv').iloc[k]
    d=d[d.id.isin(r.ids.split())]
    data=[]
    for a in d.itertuples():
        if (ROOT/'halt').exists() or (base/'stop').exists():return
        try:
            s=analyze(a)
            if not len(s):continue
            s['input']=a.filter
            s['other']=s.band!=a.filter
            print(a.id,a.filter,'scores',s.sn.round(2).tolist(),'sep',s.sep.round(2).tolist(),flush=True)
            data.append(s)
            pd.concat(data,ignore_index=True).to_csv(folder/f'stack-{k}.csv',index=False)
        except Exception as e:
            print(str(e)[:90],flush=True)
            if getattr(getattr(e,'response',None),'status_code',0) in [401,403,429]:return
        time.sleep(20)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('group')
    p.add_argument('tile',type=int)
    p.add_argument('key',type=int)
    a=p.parse_args()
    test(a.group,a.tile,a.key)
