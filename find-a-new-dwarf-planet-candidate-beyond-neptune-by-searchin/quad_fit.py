"""Link isolated and short-interval means in the four-night DECam footprint."""
from quad_object import *
def screen(i,cat):
    folder=short/f'{i:03d}'
    folder.mkdir(exist_ok=True)
    d=reduce(getobj(i))
    n,h,f,o=visit(d,list(patches())[i][:2],cat,minimum=4)
    print('output',i,len(d),n,h,len(f),flush=True)
    if f:
        pd.DataFrame(f).to_csv(folder/'fits.csv',index=False)
        pd.concat(o,ignore_index=True).to_csv(folder/'used.csv',index=False)
    (folder/'summary.json').write_text(json.dumps(dict(tile=i,n=len(d),trials=n,groups=h,passed=len(f))))

def run(minutes):
    deadline=time.monotonic()+60*minutes
    cat=Catalog()
    while True:
        for p in sorted(short.glob('???.json')):
            if (ROOT/'halt').exists() or (short/'stop').exists():return
            if (short/p.stem/'summary.json').exists():continue
            screen(int(p.stem),cat)
        if time.monotonic()>=deadline:break
        time.sleep(40)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=float,default=0.)
    a=p.parse_args()
    run(a.minutes)
