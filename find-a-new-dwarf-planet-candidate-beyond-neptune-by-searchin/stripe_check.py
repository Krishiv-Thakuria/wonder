"""Test pairs against every available Sloan run and the later PS1 stack."""
from stripe_pairs import *
from stripe_api import fields,points,requests
from season_identify import lookup
from pathlib import Path
import io


def mast(u,w):
    p=w/(u.id+'-stack.csv')
    if not p.exists():
        args=dict(ra=u.ra,dec=u.dec,radius=5/3600,columns='[objID,raStack,decStack,rPSFMag,iPSFMag,primaryDetection]')
        z=requests.get('https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/stack.csv',params=args,timeout=70)
        z.raise_for_status()
        if z.content.strip() and not z.content.startswith(b'objID,'):raise ValueError(z.content[:120])
        p.write_bytes(z.content or b'objID,raStack,decStack,rPSFMag,iPSFMag,primaryDetection\n')
        time.sleep(10)
    return pd.read_csv(p)


def inspect(q,w):
    for _,u in q.iterrows():
        ra,dec=round(u.ra,7),round(u.dec,7)
        print('source',u.id,u.run,ra,dec,flush=True)
        for k in ['stack','skybot','sloan']:
            if (ROOT/'halt').exists() or (folder/'stop').exists():return
            try:
                if k=='stack':
                    a=mast(u,w)
                    a['sep']=AS*norm(vec(a.raStack.astype(float),a.decStack.astype(float))-vec(u.ra,u.dec)) if len(a) else np.array([],float)
                    print('stack',len(a),'near',sum(a.sep<1),a.nsmallest(3,'sep')[['sep','rPSFMag','iPSFMag']].round(3).values,flush=True)
                if k=='skybot':
                    text=lookup(u,w,'645')
                    print('skybot',[line[:148] for line in text.splitlines() if '|' in line and not line.startswith('#')][:3],flush=True)
                if k=='sloan':
                    a=points(ra,dec,.10)
                    a['sep']=AS*norm(vec(a.ra,a.dec)-vec(u.ra,u.dec))
                    print('other scans',a.run.nunique()-1,'near',a[(a.run!=u.run)&(a.sep<.85)].run.nunique(),flush=True)
                    a.to_csv(w/(u.id+'-sloan.csv'),index=False)
            except (ValueError,requests.RequestException) as e:
                print('issue',k,repr(e)[:115],flush=True)
                if getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
            time.sleep(14)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tiles',nargs='+',type=int)
    for i in p.parse_args().tiles:
        w=out/f'{i:03d}'
        inspect(pd.read_csv(w/'sources.csv'),w)
