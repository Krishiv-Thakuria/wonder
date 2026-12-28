"""Test the two published dip timescales without optimizing the frequency.

Shuffle contiguous groups of bins to keep hour-scale correlations, and map
the fitted modulation in the stamp. The resampling test is conditional on
exchangeability of blocks, which can fail for long-term trends.
"""
import numpy as np
import pandas as pd
from common import tess
from train import position
from blink import write_csv


def projection(t,period):
    angle = 2*np.pi*(t-t[0])/period
    u = (t-t.mean())/np.ptp(t)
    base = np.stack([np.ones_like(t),u], axis=1)
    proj = np.linalg.pinv(base)
    harmonics = np.column_stack([np.sin(angle),np.cos(angle)])
    h = harmonics - base @ (proj @ harmonics)
    return base,proj,h


def mapped(n, sector, period, reps=20000):
    time, cube, r, x, y, w, sky = tess(n, sector, position(n))
    j,i = round(y), round(x)
    df = pd.DataFrame(cube.reshape(len(time),-1))
    df["t"] = time
    hourly = df.groupby(np.floor((time-time.min())*24)).median()
    t = hourly.pop("t").to_numpy()
    v = hourly.to_numpy()
    base,proj,h = projection(t,period)
    coefs = np.linalg.pinv(h) @ v
    amp = np.linalg.norm(coefs,axis=0).reshape(r.shape)
    py,px = np.unravel_index(np.argmax(np.where(r<2,amp,-np.inf)),r.shape)
    # Test how much residual sum of squares a fixed sine and cosine explain,
    # after removing an intercept and slope. Build a common projection matrix.
    raw = v.reshape(-1,*r.shape)[:,j,i]
    z = raw-base@(proj@raw)
    orth = np.linalg.qr(h)[0]
    uv = np.column_stack([orth,np.linalg.qr(base)[0]])
    def power(a):
        abcd = (a@uv)**2
        return abcd[:,:2].sum(1)/np.maximum(1.e-12,(a*a).sum(1)-abcd[:,2:].sum(1))
    measured = power(z[None,:])[0]
    row = dict(Mon=n, sector=sector, period=period, n_hour=len(z), x=x,y=y,
               peak_x=px,peak_y=py, nearest_peak=bool((px,py)==(i,j)),
               amp_e_s=amp[j,i], peak_e_s=amp[py,px],power=measured, trials=reps)
    rng = np.random.default_rng(n*1000+sector)
    for size in [24,48]:
        # Equal blocks of retained hourly samples. A partial block can appear anywhere.
        blocks = np.arange(len(t)+(size-len(t)%size)%size).reshape(-1,size)
        greater = 0
        for b in range(0,reps,500):
            m = min(500,reps-b)
            perm = rng.random((m,len(blocks))).argsort(axis=1)
            where = blocks[perm].reshape(m,-1)
            where = where[where<len(t)].reshape(m,-1)
            greater += (power(z[where])>=measured-1.e-10).sum()
        row[f"ge_{size}"] = greater
        row[f"tail_{size}"] = (greater+1)/(reps+1)
    return row


if __name__=="__main__":
    rows=[]
    for n,p in [(1165,5.5),(6975,2.8)]:
        for sector in (6,33,87,111):
            rows.append(mapped(n,sector,p))
    print(write_csv(rows,"cycles").round(5).to_string(index=False))
