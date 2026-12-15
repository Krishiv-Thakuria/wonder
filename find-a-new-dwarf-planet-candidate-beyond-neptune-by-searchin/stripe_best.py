"""Select unmatched Sloan detections using bit 9 of resolveStatus."""
from stripe_fields import *


def best(ra,dec,r):
    return query(f'''select top 49000 p.objID,p.run,p.ra,p.dec,p.psfMag_g as g,p.psfMag_r as r,
    p.psfMag_i as i,p.psfMagErr_r as err,p.rowv,p.colv,p.rowc,f.mjd_r,f.quality
    from dbo.fGetNearbyObjAllEq({ra:.7f},{dec:.7f},{r*60:.5f}) n
    join PhotoObjAll p on n.objID=p.objID join Field f on p.fieldID=f.fieldID
    where (p.resolveStatus & 512)>0 and p.psfMag_r between 15 and 22.6
    and p.psfMagErr_r<0.23 and p.type=6 and p.run not in (106,206)''')


def prepare(d):
    x=d.drop_duplicates('objID').copy()
    x['type']=6
    return select(x)


def download(a,b,r):
    d=best(a,b,r)
    print('sample',a,b,r,len(d),d.run.nunique(),flush=True)
    if len(d)>=49000:return
    x=prepare(d)
    print('kept',len(x),'slow',sum(x.v<8),'nights',x.mjd.astype(int).nunique(),flush=True)
    print(x.groupby('run').size().nlargest(6).to_dict(),flush=True)
    return x


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('ra',type=float,nargs='?',default=.2)
    p.add_argument('dec',type=float,nargs='?',default=0.)
    p.add_argument('r',type=float,nargs='?',default=.35)
    a=p.parse_args()
    download(a.ra,a.dec,a.r)
