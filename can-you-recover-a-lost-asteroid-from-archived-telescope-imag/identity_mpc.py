"""Extra all-sky MPCORB screen. This is *nominal*, without orbit uncertainties.

Stage one: on every elliptical entry do a rough two-body sky screen, plus a
separate orbital geometry screen independent of mean anomaly. Stage two:
integrate the union of the shortlists and check all 26 Palomar midpoints.
"""
import gzip
import hashlib
import csv
import json
import shutil
import urllib.request
from collections import Counter
from datetime import date
from functools import lru_cache
from itertools import islice

import numpy as np
from astropy.time import Time
from astropy.coordinates import get_body_barycentric_posvel
from scipy.integrate import solve_ivp

from identity_catalog import CACHE, OUT, FRAMES
from identity_compare import write
from orbit import GM, EPOCH, OBL, Model, C, AS
from astropy import units as u

URL='https://www.minorplanetcenter.net/iau/MPCORB/MPCORB.DAT.gz'
SOURCE=CACHE/'MPCORB.DAT.gz'
ARCSEC_H=AS/24
PACKED='K22O00C'

def archive():
    if not SOURCE.exists():
        part=SOURCE.with_suffix('.gz.part')
        with urllib.request.urlopen(URL,timeout=600) as response, part.open('wb') as dest:
            shutil.copyfileobj(response,dest)
        part.replace(SOURCE)

@lru_cache(None)
def jd(code):
    # MPC packed TT epoch, midnight. TT - TDB is negligible for screening.
    year=int(code[0],36)*100+int(code[1:3])
    day=date(year,int(code[3],36),int(code[4],36))
    return (day-date(2000,1,1)).days+2451544.5

def blocks():
    with gzip.open(SOURCE,'rb') as stream:
        for line in stream:
            if line.startswith(b'--------'):break
        rows=(r for r in stream if r.strip())
        while lines:=list(islice(rows,50000)):
            fields=np.array([(float(r[92:103]),float(r[70:79]),float(r[59:68]),float(r[48:57]),
                              float(r[37:46]),float(r[26:35]),jd(r[20:25].decode())) for r in lines])
            yield lines, fields

def axes(inc,node,peri):
    i,o,w=np.radians([inc,node,peri])
    ca,sa=np.cos(o),np.sin(o)
    cw,sw=np.cos(w),np.sin(w)
    ci,si=np.cos(i),np.sin(i)
    p=np.stack([ca*cw-sa*sw*ci,sa*cw+ca*sw*ci,sw*si],-1)
    q=np.stack([-ca*sw-sa*cw*ci,-sa*sw+ca*cw*ci,cw*si],-1)
    return p,q

def state(a,e,m,p,q):
    E=m+0.85*e*np.sign(np.sin(m))
    for _ in range(11):
        E-=(E-e*np.sin(E)-m)/(1-e*np.cos(E))
    assert np.max(abs(E-e*np.sin(E)-m))<1e-8
    x,y=np.cos(E),np.sin(E)
    fac=np.sqrt(1-e*e)
    r=(a*(x-e))[:,None]*p+(a*y*fac)[:,None]*q
    speed=np.sqrt(GM/a)/(1-e*x)
    v=(-speed*y)[:,None]*p+(speed*x*fac)[:,None]*q
    return np.column_stack((r,v))

def angle(a,b):
    return np.degrees(np.arctan2(np.linalg.norm(np.cross(a,b),axis=-1), np.sum(a*b,axis=-1)))

def screen():
    anchor=FRAMES[13]
    assert anchor['mid_utc'].startswith('2022-07-21')
    epoch=Time(anchor['mid_utc'])
    earth=get_body_barycentric_posvel('earth',epoch)
    sun=get_body_barycentric_posvel('sun',epoch)
    obs=OBL.inv().apply((earth[0]-sun[0]).xyz.to_value(u.au))
    obs_v=OBL.inv().apply((earth[1]-sun[1]).xyz.to_value(u.au/u.day))
    a0,d0=np.radians([float(anchor['ra_deg']),float(anchor['dec_deg'])])
    line=OBL.inv().apply([np.cos(d0)*np.cos(a0),np.cos(d0)*np.sin(a0),np.sin(d0)])
    # A rough local angular rate from the ZTF-only fit, using no catalog ID.
    sol=json.loads((OUT/'reverse.json').read_text())[0]
    fit=Model([dict(stn='I41',jd=epoch.jd+d) for d in (-.01,.01)])
    predicted=fit.predict(np.array(sol['state']))
    motion=(predicted[1]-predicted[0])*[np.cos(d0),1]*3600/.48
    a_fit,e_fit,i_fit,o_fit,w_fit,_=sol['elements_a_e_i_node_peri_M']
    peri,p90=axes(i_fit,o_fit,w_fit)
    pole=np.cross(peri,p90)
    names=set()
    numbers=set()
    with (OUT/'catalog.csv').open() as stream:
        for record in csv.DictReader(stream):
            if record['number']:
                numbers.add(('('+record['number']+')').encode())
            n=record['name']
            if record['service']=='jpl' and n[0].isdigit() and ' (' in n:
                numbers.add(('('+n.split()[0]+')').encode())
                n=n.split('(')[-1].rstrip(')')
            names.add(n.encode())
    count=Counter()
    passing=[]
    for lines,fields in blocks():
        count['rows']+=len(lines)
        ok=(fields[:,0]>0)&(fields[:,1]>=0)&(fields[:,1]<1)
        count['nonelliptic']+=int((~ok).sum())
        indices=np.where(ok)[0]
        a,e,i,node,w,M,t=fields[ok].T
        p,q=axes(i,node,w)
        pole_diff=angle(np.cross(p,q),pole)
        peri_diff=angle(p,peri)
        # The geometry check is deliberately phase-independent. No cut on H.
        shape=(abs(a-a_fit)<.35)&(abs(e-e_fit)<.12)&(pole_diff<5)&(peri_diff<15)
        m=(np.radians(M)+(epoch.tdb.jd-t)*np.sqrt(GM/a**3))%(2*np.pi)
        pv=state(a,e,m,p,q)
        delta=pv[:,:3]-obs
        distance=np.linalg.norm(delta,axis=1)
        sep=angle(delta,line)
        velocity=OBL.apply(pv[:,3:]-obs_v)
        east=velocity@[-np.sin(a0),np.cos(a0),0]*ARCSEC_H/distance
        north=velocity@[-np.sin(d0)*np.cos(a0),-np.sin(d0)*np.sin(a0),np.cos(d0)]*ARCSEC_H/distance
        velerr=np.hypot(east-motion[0],north-motion[1])
        field=(sep<1)|((sep<6)&(velerr<35))
        count['geometry']+=int(shape.sum())
        count['sky']+=int(field.sum())
        # Add the service results regardless of these cuts wherever the
        # MPC readable field has such a number or designation.
        in_fields=np.array([r[166:194].strip().split(b') ')[-1] in names or
            r[166:194].strip().split(b' ',1)[0] in numbers for r in lines])[ok]
        count['catalog_labels_matched']+=int(in_fields.sum())
        for j in np.flatnonzero(field|shape|in_fields):
            k=indices[j]
            r=lines[k]
            ident=r[:7].decode().strip()
            label=r[166:194].decode('latin1').strip()
            meta=dict(packed=ident,name=label,arc=r[127:136].decode().strip(),
                      service_lookup=bool(in_fields[j]),sky_screen=bool(field[j]),geometry_screen=bool(shape[j]),
                      pole_deg=float(pole_diff[j]),peri_deg=float(peri_diff[j]),
                      rough_sep_deg=float(sep[j]),rough_rate_err_arcsec_h=float(velerr[j]))
            passing.append((meta,fields[k]))
    count['union']=len(passing)
    print('screen',count,flush=True)
    print('epochs',Counter(float(s[1][-1]) for s in passing).most_common(8),flush=True)
    print('control',[s for s in passing if s[0]['packed']==PACKED],flush=True)
    return passing,dict(count)

def shortlist():
    archive()
    rows,counts=screen()
    return rows,counts

def integration(rows,counts):
    a,e,i,node,w,M,t=np.asarray([el for _,el in rows]).T
    p,q=axes(i,node,w)
    # Convert the MPC heliocentric ecliptic state to equatorial coordinates.
    s=OBL.apply(state(a,e,np.radians(M),p,q).reshape(-1,3)).reshape(-1,6)
    obs=[dict(stn='I41',jd=Time(row['mid_utc']).jd) for row in FRAMES]
    # Two additional endpoints only extend the planetary interpolation table.
    model=Model(obs+[dict(stn='I41',jd=x) for x in (min(t),max(t))])
    times=model.t[:-2]
    sun=model.sun(times)
    loc=model.observer[:-2]
    def rhs(tx,block):
        arr=block.reshape(-1,6)
        x=arr[:,:3]
        planets=model.planets(tx)
        delta=planets[None,:,:]-x[:,None,:]
        def r3(y):
            return y/np.sum(y*y,axis=-1,keepdims=True)**1.5
        acc=-GM*r3(x)+np.einsum('j,ijk->ik',model.mu,r3(delta)-r3(planets))
        return np.column_stack((arr[:,3:],acc)).ravel()

    def solve(tx,block):
        # Integrate first to the edge of the test interval, then retain
        # a dense solution for the month. Resolve the light time per body.
        kwargs=dict(method='DOP853',rtol=1.e-11,atol=1.e-13,max_step=8.)
        start=tx-EPOCH
        end=max(times)+.01 if start>max(times) else min(times)-.5
        finish=min(times)-.5 if start>max(times) else max(times)+.01
        forward=solve_ivp(rhs,(start,end),block.ravel(),**kwargs)
        if not forward.success:raise ValueError(forward.message)
        series=solve_ivp(rhs,(end,finish),forward.y[:,-1],dense_output=True,**kwargs)
        if not series.success:raise ValueError(series.message)
        positions=series.sol(times).T.reshape(len(times),-1,6)
        # Taylor expansion for light time, including acceleration.
        acc=np.array([rhs(tt,x).reshape(-1,6)[:,3:] for tt,x in zip(times,positions)])
        delay=np.zeros((*positions.shape[:2],1))
        for k in range(4):
            heliocentric=positions[:,:,:3]-delay*positions[:,:,3:]+.5*delay**2*acc
            displacement=heliocentric-loc[:,None,:]+model.sun(times[:,None]-delay[:,:,0])-sun[:,None,:]
            delay=np.linalg.norm(displacement,axis=2,keepdims=True)/C
        return displacement/np.linalg.norm(displacement,axis=2,keepdims=True)

    unit=np.empty((len(times),len(rows),3))
    for time in np.unique(t):
        idx=np.flatnonzero(t==time)
        for group in np.array_split(idx,(len(idx)+49)//50):
            unit[:,group,:]=solve(time,s[group])
    ra,dec=np.radians([[float(r['ra_deg']),float(r['dec_deg'])] for r in FRAMES]).T
    sight=np.column_stack([np.cos(ra)*np.cos(dec),np.sin(ra)*np.cos(dec),np.sin(dec)])
    errors=3600*angle(unit,sight[:,None,:])
    ranking=[]
    for j,(meta,el) in enumerate(rows):
        residuals=errors[:,j]
        ranking.append(dict(**meta,median_arcsec=float(np.median(residuals)),rms_arcsec=float(np.sqrt(np.mean(residuals**2))),
                            closest_arcsec=float(np.min(residuals)),max_arcsec=float(np.max(residuals)),
                            within_60arcsec=int((residuals<=60).sum()),nearest_frame=FRAMES[int(residuals.argmin())]['ff']))
    ranking.sort(key=lambda r:r['median_arcsec'])
    write('mpcorb.csv',ranking)
    write('mpcorb-distances.csv',[dict(packed=meta['packed'],**{
        h['ff']:round(errors[k,j],4) for k,h in enumerate(FRAMES)}) for j,(meta,el) in enumerate(rows)])
    summary={'source':URL,'sha256':hashlib.file_digest(SOURCE.open('rb'),'sha256').hexdigest(),
             **counts,'target':next(r for r in ranking if r['packed']==PACKED),
             'next_median':next(r for r in ranking if r['packed']!=PACKED),
             'nearest_individual_alternative':min((r for r in ranking if r['packed']!=PACKED),key=lambda x:x['closest_arcsec'])}
    (OUT/'mpcorb-summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))

if __name__=='__main__':
    integration(*shortlist())
