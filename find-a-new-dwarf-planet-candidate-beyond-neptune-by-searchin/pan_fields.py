"""Download bounded Pan-STARRS few-visit fields, starting with controls."""
from pan_pairs import *
from pathlib import Path

# Controls only determine pointing. Candidate construction never reads the orbit.
controls=[('Eris',25.1,-3.8),('Sedna',53.35,6.95),('Gonggong',334.9,-13.7),
          ('Orcus',148.4,-7.2),('Makemake',190.4,26.8),('Haumea',207.7,18.1)]


def fields(radius=.65):
    rows=[(x,y,radius) for k,x,y in controls]
    for lat in [18.,-18.,29.,-29.,9.,-9.]:
        for k in range(15):
            ra=(24.+k*137.508+.2*lat)%360.
            dec=np.rad2deg(np.arctan(np.tan(np.deg2rad(23.439))*np.sin(np.deg2rad(ra))))+lat
            if dec< -27 or dec>60:continue
            # Avoid the highest densities in this pilot.
            pole=vec(192.85948,27.12825)
            if abs(np.rad2deg(np.arcsin(vec(ra,dec)@pole)))<18:continue
            rows.append((round(ra,5),round(float(dec),5),radius))
    return rows


def run(start,stop,rad,delay):
    import json
    last=0
    errors=0
    for i,(ra,dec,r) in enumerate(fields(rad)):
        if i<start or i>=stop:continue
        if (ROOT/'halt').exists() or (dest/'stop').exists():return
        if sum(p.stat().st_size for p in folder.rglob('*') if p.is_file())>370e6:return
        w=dest/f'{i:03d}'
        if (w/'stats.json').exists():continue
        try:
            time.sleep(max(0,last+delay-time.monotonic()))
            if (ROOT/'halt').exists() or (dest/'stop').exists():return
            d=fetch(ra,dec,r)
            last=time.monotonic()
            x=prepare(d)
            w.mkdir(exist_ok=True,parents=True)
            stat=dict(tile=i,ra=ra,dec=dec,radius=r,raw=len(d),kept=len(x),same_band=int(sum(x.nfilters==1)))
            if i<len(controls):
                name=controls[i][0]
                z=truth(x,name)
                z.to_csv(w/'truth.csv',index=False)
                stat.update(name=name,control=len(z),dates=z.mjd.astype(int).nunique())
            tmp=w/'stats.tmp'
            tmp.write_text(json.dumps(stat))
            tmp.replace(w/'stats.json')
            print(stat,flush=True)
            errors=0
        except (ValueError,AssertionError,requests.RequestException) as e:
            print(i,type(e).__name__,str(e)[:100],flush=True)
            if isinstance(e,requests.HTTPError) and e.response.status_code in [401,403,429]:return
            errors+=1
            last=time.monotonic()+25*errors
            if errors>=3:return


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=6)
    p.add_argument('--radius',type=float,default=.65)
    p.add_argument('--delay',type=float,default=32.)
    a=p.parse_args()
    run(a.start,a.stop,a.radius,max(a.delay,25.))
