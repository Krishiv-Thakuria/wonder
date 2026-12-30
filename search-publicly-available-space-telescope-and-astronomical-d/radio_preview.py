"""Measure relative brightness on the catalog's previews. No power calibration."""
import tarfile
import requests
import numpy as np
import pandas as pd
from PIL import Image
from radio_data import CACHE,FIG

URL='https://zenodo.org/records/7600403/files/static.tar.gz'
GROUPS=[1362,1363,1368,1466,1471]


def previews():
    names={f'static/lband2019/thumbs/HIP25486_{k}.png~':CACHE/f'HIP25486_{k}_alt.png'
           for k in GROUPS}
    missing={k:v for k,v in names.items() if not v.exists()}
    if missing:
        # Stream only until the five specified large thumbnails are found.
        with requests.get(URL,stream=True,timeout=(15,90)) as response:
            response.raise_for_status()
            with tarfile.open(fileobj=response.raw,mode='r|gz',bufsize=524288) as tar:
                for m in tar:
                    if m.name not in missing or not m.isfile() or m.size>300000:continue
                    blob=tar.extractfile(m).read()
                    assert blob.startswith(b'\x89PNG\r\n\x1a\n')
                    missing.pop(m.name).write_bytes(blob)
                    if not missing:break
        assert not missing
    return list(names.values())


def measure(path):
    rgb=np.asarray(Image.open(path).convert('RGB'),float)
    assert rgb.shape==(277,274,3)
    light=rgb@np.array([.2126,.7152,.0722])
    # Fixed geometry of the larger L-band plots, omitting panel borders.
    # Relative pixel positions absorb the differing frequency axes.
    edges=[12,53,94,135,176,217,259]
    ys=[np.arange(a+3,b-2) for a,b in zip(edges,edges[1:])]
    on=np.concatenate(ys[::2])
    x=light[on,95:211].argmax(axis=1)+95
    # Fit only the three ON panels. Reject outlying row maxima.
    use=np.ones(len(on),dtype=bool)
    for _ in range(3):
        curve=np.poly1d(np.polyfit(on[use],x[use],2))
        use=abs(x-curve(on))<=4
    assert use.mean()>.8
    offsets=np.r_[0,-np.arange(8,31),np.arange(8,31)]
    rows=[]
    for i,y in enumerate(ys):
        centers=np.rint(curve(y)).astype(int)
        xx=centers[None,:,None]+offsets[:,None,None]+np.arange(-1,2)
        assert xx.min()>=26 and xx.max()<233
        v=light[y[None,:,None],xx].mean(axis=(1,2))
        rows.append(dict(group=int(path.stem.split('_')[1]),panel=i+1,
           direction='OFF' if i%2 else 'ON',x_start=centers[0],x_end=centers[-1],
           track=v[0],control_median=np.median(v[1:]),control_max=max(v[1:]),
           as_bright=sum(v[1:]>=v[0]),n_controls=len(v)-1))
    return rows


if __name__=='__main__':
    rows=[]
    for path in previews():rows.extend(measure(path))
    d=pd.DataFrame(rows)
    print(d.round(2).to_string(index=False))
    d.to_csv(FIG/'off_source.csv',index=False,float_format='%.8g')
