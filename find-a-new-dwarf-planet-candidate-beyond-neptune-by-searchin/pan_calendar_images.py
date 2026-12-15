"""Test PS1 paths from the cadence screen on held-out ZTF nights."""
import ztf_paths as zp
from pan_cadence import root
from ztf_paths import *
def config(key,freeze):
    i,k,start,end={1021:(102,1,58208,58403),463:(46,3,58240,58440)}[key]
    if freeze:
        for kind in ['timestamps','state','means','detections']:
            name=f'pan-{i}-{k}-{kind}.csv'
            shutil.copyfile(root/f'{i:03d}'/name,saved/name)
    cases[key]=(i,k)
    g=fit(key)
    xy=g.predict(np.arange(start,end,8.),'I41')[0]
    ra,dec=np.median(xy,axis=0)
    cases[key]=(i,k,round(ra,3),round(dec,3),start,end,1.65)
    print('plan',cases[key],xy.min(axis=0),xy.max(axis=0),flush=True)
    prepare(key,False)
def one(key,count):
    config(key,True)
    zt.collect(key,count)
    plan=pd.read_csv(folder/f'case{key}.csv').head(count)
    if len(plan)<4:return
    a,r=pix.test(key,plan)
    for x,t in [(a,'measured'),(r,'offsets'),(plan,'plan')]:
        x.to_csv(saved/f'irsa-{key}-{t}.csv',index=False)
    pix.report(key,a,r)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('keys',type=int,nargs='+')
    p.add_argument('--limit',type=int,default=19)
    a=p.parse_args()
    for k in a.keys:
        one(k,a.limit)
        time.sleep(20)
