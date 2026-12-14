"""Can measurements under other labels veto a putative moving source?"""
from survivor_ps1 import additional
from survivors import candidate
from sky import DATA,rows,norm,AS,vec,lonlat
from pixels import project
from legacy import request,frames,score
import pandas as pd,numpy as np

def run():
    allrows=rows()
    for tag,seed in additional:
        g,x,st=candidate(tag,seed)
        for label in np.unique(x['name']):
            a=x[x['name']==label]
            station=a['code'][0]
            name=label.decode().strip()
            u=vec(a['ra'],a['dec'])
            origin=lonlat(u.mean(axis=0))
            t=a['mjd'].mean()
            b=allrows[(allrows['code']==station)&(abs(allrows['mjd']-t)<.5)]
            near=b[norm(vec(b['ra'],b['dec'])-vec(*origin))*AS<.55]
            if len(near)>len(a):
                pos=project(np.stack([near['ra'],near['dec']],axis=1),origin)
                co,cov,_=g.predict(near['mjd'],station)
                q=project(co,origin)
                print('cluster',name,'rows',len(near),'labels',len(np.unique(near['name'])),
                      'hours',round(np.ptp(near['mjd'])*24,4),flush=True)
                def rms(p):return np.sqrt(np.mean(norm(p-p.mean(axis=0))**2))
                delta=q[near['mjd'].argmax()]-q[near['mjd'].argmin()]
                print('RMS stationary',rms(pos),'RMS moving after fitting shift',rms(pos-q),'expected motion',delta,norm(delta),flush=True)
                for r,h in zip(near,pos):print(r['name'],r['mjd'],h.round(3),r['mag'],r['band'])
            if station!=b'T09':continue
            try:
                path=request('constant_'+name,*origin,size=180)
                out=[]
                for fr in frames(path):
                    rec=score(fr,origin)
                    if rec and abs(rec['mjd']-t)>2:out.append(rec)
                if len(out):
                    d=pd.DataFrame(out)
                    d.to_csv(DATA/('constant_'+name+'.csv'),index=False)
                    print('DECam references',name,len(d),d.mjd.min(),d.mjd.max(),flush=True)
                    print(d.groupby('band').sn.agg(['count','min','median','max']).round(3))
                else:print('no references',name)
            except Exception as e:print(name,'cutouts inaccessible',repr(e)[:120],flush=True)
if __name__=='__main__':run()
