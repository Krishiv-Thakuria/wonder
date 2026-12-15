"""Verify predictions on calibrated DECam images for two crowded orbits and one deep one."""
from plane45 import *
from plane_repeat import dest,report
from galactic_case import omitted
from galactic_null import report as controls
from north_check import w as deep,load as northern
import shutil

saved=Path('measurements')
def freeze():
    for name in ['plane52.csv','plane52-skybot.csv']:shutil.copyfile(dest/name,saved/name)
    for i,key in enumerate(labels):
        w=folder/key
        for k,p in [('input','input'),('checks','plane70-checks'),('visits','plane70-predictions'),('decaps','decaps')]:
            if (w/(p+'.csv')).exists():shutil.copyfile(w/(p+'.csv'),saved/f'plane45-{i}-{k}.csv')
    shutil.copyfile(folder/labels[0]/'null.csv',saved/'plane45-shift.csv')
    packets=[]
    for i,exp in [(0,854489),(0,853799),(1,742737),(2,381504)]:
        w=folder/labels[i] if i<2 else deep
        x=pd.read_csv(w/f'pixel-{exp}.csv')
        raw=w/f'region-{exp}.json'
        import json
        row=next(r for r in json.loads(raw.read_text())[1:] if r['archive_filename'].endswith(x.id.iloc[0]))
        packets.append(x.assign(test=i,expnum=exp,archive_md5=row['md5sum']))
    pd.concat(packets,ignore_index=True).to_csv(saved/'plane-extra-images.csv',index=False)

def replay():
    report(False)
    controls(pd.read_csv(saved/'plane45-shift.csv'))
    img=pd.read_csv(saved/'plane-extra-images.csv')
    for i in range(3):
        if i<2:
            d=pd.read_csv(saved/f'plane45-{i}-input.csv')
            r=d.iloc[0]
            g=Fit(d.mjd,'W84',d.ra,d.dec,.2,epoch=r.epoch,limits=(53000.,62500.)).solve(r[cols].to_numpy(float))
            omitted(d,g)
            v=pd.read_csv(saved/f'plane45-{i}-visits.csv')
            print('extra pointings',len(v),'dates',v.mid.astype(int).nunique())
            path=saved/f'plane45-{i}-checks.csv'
            if path.exists():print('nearest in wider sample',pd.read_csv(path).sep.min())
        else:d,g=northern(False)
        for x in img[img.test==i].itertuples():
            p,c,_=g.predict(np.array([x.mjd]),'W84')
            delta=AS*norm(vec(*p[0])-vec(x.pred_ra,x.pred_dec))
            assert delta<.02 and abs(x.sn-x.flux/x.flux_err)<1.e-5
            print('image',x.expnum,x.chip,x.band,'sigma',round(x.sigmax,3),'sn',round(x.sn,2),'higher',x.exceed,'/',x.controls)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    if p.parse_args().freeze:freeze()
    replay()
