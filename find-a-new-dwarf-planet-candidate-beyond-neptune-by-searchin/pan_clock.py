"""Compare visit calendars and individual detection times for all six pointings."""
from pan_solo_check import *
from pan_cadence import distance
def freeze():
    epochs=[]
    logs=[]
    packed={name:[] for name in ['means','state','detections']}
    for i in range(6):
        x=solo(i)
        epochs.append(pd.DataFrame({'tile':i,'time':np.unique(x.mjd)}))
        w=work/f'{i:03d}'
        s=json.loads((w/'stats.json').read_text())
        h=s.pop('hits',[0]*9)
        s.update({f'offset{j}':n for j,n in enumerate(h)})
        logs.append(s)
        for k in range(s.get('results',0)):
            for name,rows in packed.items():
                d=pd.read_csv(w/f'pan-{i}-{k}-{name}.csv')
                rows.append(d.assign(tile=i,case=k))
    for name,rows in packed.items():pd.concat(rows,ignore_index=True).to_csv(saved/f'ps-clock-{name}.csv',index=False)
    pd.concat(epochs,ignore_index=True).to_csv(saved/'ps-clock-times.csv',index=False)
    pd.DataFrame(logs).to_csv(saved/'ps-clock-stats.csv',index=False)
def run():
    def load(label):return pd.read_csv(saved/f'ps-clock-{label}.csv')
    log=load('stats')
    print('counts',log.drop(columns='tile').sum().to_dict(),flush=True)
    epochs=load('times')
    tests=[]
    for _,s in load('state').iterrows():
        def select(q):return q[(q.tile==s.tile)&(q.case==s.case)].copy()
        p=select(load('means'))
        d=select(load('detections'))
        t,result=check(s,p,d)
        dt=distance(p.mjd.to_numpy(),select_times(epochs,s.tile))
        truegap=t.groupby('objID').time_gap.min().loc[p.objID].values
        print('screen',s.tile,s.case,'groups',len(p),'missing',sum(truegap>.20),'rejected',sum(dt>.022),flush=True)
        tests.append(pd.DataFrame(dict(tile=s.tile,case=s.case,oid=p.objID,actual=truegap,clock=dt)))
    a=pd.concat(tests,ignore_index=True)
    print(pd.crosstab(a.actual>.2,a.clock>.022))
    assert (a.actual>.2).sum()==5 and (a.clock>.022).equals(a.actual>.2)
    print('largest accepted gap',a.loc[a.actual<=.2,'clock'].max(),'smallest rejected',a.loc[a.actual>.2,'clock'].min(),flush=True)
def select_times(d,i):
    return d.loc[d.tile==i,'time'].values
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    args=p.parse_args()
    if args.freeze:freeze()
    run()
