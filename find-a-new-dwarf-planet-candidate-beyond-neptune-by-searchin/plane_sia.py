"""Identify calibrated single exposures at positions predicted in the plane."""
from plane45 import *
from astropy.io.votable import parse_single_table
import requests,io,gzip


def select(label):
    d=pd.read_csv(folder/label/'plane70-predictions.csv')
    d=d[(d.sigma<1.5)&(d.sep<.97)].copy()
    d['day']=d.mid.astype(int)
    d['score']=d.margin-1.8*d.sigma-.65*d.fwhm
    return d.sort_values('score',ascending=False).drop_duplicates('day')


def find(label,r,mode='calibrated/nsa'):
    p=folder/label/f"sia-{int(r.expnum)}-{mode.replace('/','_')}.xml.gz"
    if not p.exists():
        q={'POS':f'{r.ra0:.7f},{r.dec0:.7f}','SIZE':'.018,.018','FORMAT':'image/fits'}
        with requests.get('https://datalab.noirlab.edu/sia/'+mode,params=q,stream=True,timeout=(25,150)) as reply:
            reply.raise_for_status()
            raw=bytearray()
            for chunk in reply.iter_content(65536):
                raw.extend(chunk)
                if len(raw)>12000000:raise ValueError('too many images')
        if b'VOTABLE' not in raw or b'</VOTABLE>' not in raw:raise ValueError('no VOTable')
        p.write_bytes(gzip.compress(raw))
    h=parse_single_table(io.BytesIO(gzip.decompress(p.read_bytes()))).to_table(use_names_over_ids=True)
    return h.to_pandas()


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--mode',default='calibrated/nsa')
    p.add_argument('--limit',type=int,default=1)
    a=p.parse_args()
    for key in labels:
        for r in select(key).head(a.limit).itertuples():
            if (ROOT/'halt').exists():raise SystemExit
            print(key,r.expnum,r.ra0,r.dec0,r.margin,r.sigma,flush=True)
            try:
                d=find(key,r,a.mode)
                print('found',len(d),list(d.columns),flush=True)
                print(str(d.iloc[0].to_dict())[:1300] if len(d) else 'empty',flush=True)
            except Exception as e:
                print(type(e).__name__,str(e)[:105],flush=True)
                if getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):raise SystemExit
            time.sleep(30)
