"""Independent image photometry for long-gap intersurvey paths."""
import argparse,time
from exchange_id import input_data,np,pd
from fink_tests import images,stamps
from south_images import request,frames,score,recover
from crowded_confirmation import filters
from survey_api import ROOT


def run(i,trial,mode):
    w,x,f=input_data(i,trial)
    if mode=='PS1':
        p=w/'ps1'
        p.mkdir(exist_ok=True)
        images(f,p,32)
    if mode=='Rubin':
        z=stamps([s[1:] for s in x[x.station=='X05'].id])
        print(z.round(4).to_string(index=False),flush=True)
        z.to_csv(w/'stamps.csv',index=False)
    if mode!='DECam':return
    a=pd.read_csv(w/'plane70-predictions.csv')
    a=a[(a.sep<.87)&(a.sigma<.55)&a['filter'].isin(['i','g','r','z'])].copy()
    if (i,trial)==(1,5768):
        a['recent']=a.mjd>57700
        a=a.sort_values(['recent','margin','sep'],ascending=[False,False,True])
        a=a.assign(day=a.mid.astype(int)).drop_duplicates('day').head(7)
    a['ra'],a['dec']=a.ra0,a.dec0
    a['expected']=x.V.median()-a['filter'].map(filters)
    tag=f'exchange-{i}-{trial}'
    (w/'support').mkdir(exist_ok=True)
    a.to_csv(w/'support'/(tag+'-pred.csv'),index=False)
    got=[]
    for r in a.itertuples():
        if (ROOT/'halt').exists():break
        try:
            p=request('season-'+tag+'-'+str(r.expnum),r.ra,r.dec,size=144)
            g=next(v for v in frames(p) if v[0]['expnum']==r.expnum)
            result=score(g,[r.ra,r.dec])
            if result is None:continue
            got.append(dict(target=True,expected=r.expected,pred_exp=r.expnum,sigma=r.sigma,**result))
            print('predicted',r.expnum,r.mid,r.expected,r.sigma,result['sn'],flush=True)
        except Exception as e:print('unavailable',r.expnum,type(e).__name__,flush=True)
        time.sleep(5)
    if got:
        pd.DataFrame(got).to_csv(w/(tag+'-legacy.csv'),index=False)
        recover(tag,folder=w,fitted=(f,x))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tile',type=int)
    p.add_argument('trial',type=int)
    p.add_argument('mode',choices=['DECam','Rubin','PS1'])
    a=p.parse_args()
    run(a.tile,a.trial,a.mode)
