"""Follow additional Pan-STARRS paths in the ZTF public image archive."""
import ztf_target as zt
import ztf_pixels as pix
from ztf_frames import *
from pan_review import out,site,states,Fit
import shutil,argparse

cases={46:(46,2,301.13,-11.48,58240,58440,1.18),70:(70,0,28.93,25.92,58320,58520,1.67),
    22:(22,0,124.0,1.45,58430,58605,1.97),892:(89,2,59.35,27.2,58390,58555,1.5)}


def fit(key,live=False):
    i,k,*_=cases[key]
    d=pd.read_csv(saved/f'pan-{i}-{k}-timestamps.csv')
    r=pd.read_csv(saved/f'pan-{i}-{k}-state.csv').iloc[0]
    a=d[d.used]
    g=Fit(a.mjd.values,site,a.ra.values,a.dec.values,.25,epoch=r.epoch,limits=(54500.,61600.)).solve(r[states].values.astype(float))
    print(i,k,len(a),'rms',g.rms,'V',a.V.median(),flush=True)
    return g


def prepare(key,freeze):
    i,k,*params=cases[key]
    if freeze:
        for kind in ['timestamps','state','means','detections']:
            name=f'pan-{i}-{k}-{kind}.csv'
            shutil.copyfile(out/f'{i:03d}'/name,saved/name)
    zt.detection=fit
    pix.detection=fit
    zt.meta=lambda *args:meta(*params)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('keys',nargs='+',type=int)
    p.add_argument('--limit',type=int,default=15)
    p.add_argument('--freeze',action='store_true')
    opts=p.parse_args()
    for k in opts.keys:
        prepare(k,opts.freeze)
        try:
            zt.collect(k,opts.limit)
            plan=pd.read_csv(folder/f'case{k}.csv').head(opts.limit)
            if len(plan)<4:continue
            a,r=pix.test(k,plan)
            if opts.freeze:
                plan.to_csv(saved/f'irsa-{k}-plan.csv',index=False)
                a.to_csv(saved/f'irsa-{k}-measured.csv',index=False)
                r.to_csv(saved/f'irsa-{k}-offsets.csv',index=False)
            pix.report(k,a,r)
        except (requests.RequestException,ValueError) as e:
            print('problem',k,str(e)[:130],flush=True)
            if getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):break
            time.sleep(45)
