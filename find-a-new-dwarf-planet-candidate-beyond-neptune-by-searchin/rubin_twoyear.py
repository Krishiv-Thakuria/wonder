"""Compare two-apparition solutions with independent isolated archival detections."""
from rubin_opjoin import *
from fink_precovery import precover
import json
from pathlib import Path

groups=[(27,0),(29,0),(32,0),(33,0),(33,1),(35,0),(38,1)]
root=stream/'priors'


def all_cases():
    root.mkdir(exist_ok=True,parents=True)
    out=[]
    for i,k in groups:
        old,a,b=load(i,k,'',False)
        g=join(i,k,b['name'],False)
        out.append((b['name'],g))
    for i,k in [(37,0),(38,0)]:
        a=pd.read_csv(saved/f'winter-{i}-positions.csv')
        b=pd.read_csv(saved/f'winter-{i}-fit.csv').iloc[0]
        g=solve(to_obs(a),b[cols].values.astype(float),b.epoch)
        print('unassigned',i,'H',b.H,'V',b.V,'rms',g.rms,'hold',b.hold,'r',elements(g.state)['r'],flush=True)
        out.append((f'field{i}',g))
    return out


def summary():
    a=pd.read_csv(saved/'winter-counts.csv')
    print('fields',len(a),'totals',a[['received','kept','endpoints','kinematic','seeds','quadruples','accepted']].sum().to_dict(),flush=True)


def freeze():
    records=[]
    for i in range(33,49):
        w=stream/f'{i:03d}'
        a,b,c=[json.loads((w/key).read_text()) for key in ['sample.json','op-seed.json','op-done.json']]
        records.append({**a,**c,'endpoints':b[0],'kinematic':b[1]})
    pd.DataFrame(records).to_csv(saved/'winter-counts.csv',index=False)
    for i in [37,38]:
        for key,tag in [('solutions','fit'),('observed','positions')]:
            d=pd.read_csv(stream/f'{i:03d}'/f'op-{key}.csv')
            d[d.case==0].to_csv(saved/f'winter-{i}-{tag}.csv',index=False)


def run(search):
    summary()
    for label,g in all_cases():
        if search:
            np.savez(root/(label.replace(' ','_')+'-joint.npz'),state=g.state,epoch=g.epoch,cov=g.cov)
            precover(label,root)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--search',action='store_true')
    args=p.parse_args()
    if args.freeze:freeze()
    run(args.search)
