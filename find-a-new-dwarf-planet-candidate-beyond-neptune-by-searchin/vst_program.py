"""Alternate independent PS1 epochs of the control and test orbits."""
from vst_warps import *
def run(stop):
    errors=0
    failed=set()
    for n in (5,12,20,30,42):
        if n>stop:return
        for k in [0,666,613,619,635]:
            if (ROOT/'halt').exists() or (base/'stop').exists():return
            if k in failed:continue
            try:
                work(k,n)
                errors=0
            except Exception as e:
                failed.add(k)
                print(k,type(e).__name__,str(e)[:100],flush=True)
                if getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
                errors+=1
                if errors>=2:return
                time.sleep(55)
            time.sleep(12)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--max',type=int,default=30)
    run(p.parse_args().max)
