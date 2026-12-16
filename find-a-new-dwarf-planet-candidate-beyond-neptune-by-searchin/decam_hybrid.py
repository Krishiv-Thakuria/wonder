"""Use a measured angular velocity to join two isolated DECam sources in a season."""
from decam_angularrate import *
from survey_match import prepare
from survey_download import fields
import ctypes as ct,subprocess
workspace=ROOT/'hybrid'
def patches():
    for i,(ra,dec,r) in fields():
        f=ROOT/'fields'/f'{i:04d}.csv.gz'
        if f.exists():yield 'a'+str(i),ra,dec,r,f
    for a in pd.read_csv(ROOT/'outer'/'fields.csv').itertuples():
        f=ROOT/'outer'/f'{a.tile:03d}.csv.gz'
        if f.exists():yield 'b'+str(a.tile),a.ra,a.dec,a.radius,f

def anchors():
    q=[]
    for f in sorted(work.glob('????/rates.csv.gz')):
        try:d=pd.read_csv(f)
        except pd.errors.EmptyDataError:continue
        if not len(d):continue
        t=normal(d)
        v=t[(t.sig>2.1)&(t.hmin<6.05)&(t.span>.17)&(t.V>16.5)&(t.bsemi>.57*t.asemi)&(t.V<24.28)]
        if len(v):q.append(v.assign(field=int(f.parent.name)))
    return pd.concat(q,ignore_index=True).drop_duplicates('id').reset_index(drop=True)

def layout():
    workspace.mkdir(exist_ok=True)
    a=anchors()
    print('anchors',len(a),'three',sum(a.ndet>2),'strong',sum(a.sig>4.),flush=True)
    tree=cKDTree(vec(a.ra,a.dec))
    rows=[]
    for key,ra,dec,r,f in patches():
        j=tree.query_ball_point(vec(ra,dec),(r+1.16)*3600/AS)
        x=a.iloc[j]
        if not len(x):continue
        sep=AS*norm(vec(x.ra,x.dec)-vec(ra,dec))/3600.
        rows.append(dict(key=key,ra=ra,dec=dec,r=r,inside=int(sum(sep<r)),high=sum((sep<r)&(x.sig>3.25)),n=len(j),strong=sum(x.sig>4.),size=round(f.stat().st_size/1.e6,3)))
    d=pd.DataFrame(rows).sort_values(['high','inside'],ascending=False)
    print(d.sum(numeric_only=True).round(1).to_dict())
    print(d.head(12).round(3).to_string(index=False))
    d.to_csv(workspace/'layout.csv',index=False)
    a.to_csv(workspace/'anchors.csv.gz',index=False)
    return a,d
if __name__=='__main__':layout()
