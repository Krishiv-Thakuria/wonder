"""Predict SkyMapper DR4 entries from motion triples that include DECam."""
from decam_fourth import *
from sky_drift import fields,file,filtered,get,prepare as southern,stop,site
dest=out/'southern'
def run():
    p,s,v=inputs()
    s=s[(s.V<23.05)&(s.H<6.7)]
    print('motion',len(p),'trials',len(s),flush=True)
    fn=build(dest)
    for r in fields().itertuples():
        if stop():return
        flag=dest/f'{r.tile}.json'
        sql=filtered(r)
        if flag.exists() or not file(sql).exists():continue
        take=norm(v[s.index]-vec(r.ra,r.dec))*AS<22*3600
        a=s[take].copy().reset_index(drop=True)
        if not len(a):continue
        d=southern(get(sql))
        if not len(d):continue
        q,tot=match(fn,d,a,(r.ra,r.dec,r.radius+.025),dest,window=6600.,station=site,seeds=p)
        counts=[0]*9
        if len(q):
            q['dv']=abs(a.V.to_numpy()[q.trial]-d.V.to_numpy()[q.member])
            q['trial']=a.trial.to_numpy()[q.trial]
            q=q[(q.dv<1.25)&(q.sep<2.2)].copy()
            if len(q):
                counts=q.groupby('control').size().reindex(range(9),fill_value=0).to_list()
                for k in ['ra','dec','mjd','ngood','V','object_id','rms_epoch']:
                    q[k]=d[k].to_numpy()[q.member]
                q.to_csv(dest/f'{r.tile}.csv',index=False)
        print(r.tile,len(a),len(d),tot.tolist(),counts,flush=True)
        flag.write_text(json.dumps(dict(tile=r.tile,n=len(d),trials=len(a),counts=tot.tolist(),hits=counts)))
if __name__=='__main__':run()
