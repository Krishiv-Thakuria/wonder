"""Fit straight-line velocities to released four-hour tracks in detector coordinates."""
from pathlib import Path
import numpy as np
import pandas as pd


def velocity(d,cols):
    return np.polyfit(d.hours.to_numpy(),d[cols].to_numpy(),1)[0]


def check(d):
    a=velocity(d,['x_jpl','y_jpl'])
    b=velocity(d,['x_scaled','y_scaled'])
    u=velocity(d,['x','y'])
    def angle(v):
        return np.degrees(np.arctan2(abs(v[0]*a[1]-v[1]*a[0]),v@a))
    return dict(vx=b[0],vy=b[1],jpl_x=a[0],jpl_y=a[1],
           ratio=np.linalg.norm(b)/np.linalg.norm(a),angle=angle(b),
           raw_ratio=np.linalg.norm(u)/np.linalg.norm(a),raw_angle=angle(u))


def run():
    folder=Path('findings')
    data=pd.read_csv(folder/'hour_tracks.csv')
    rows=[]
    for name,d in data.groupby('name'):
        assert len(d)==9 and np.all(np.diff(d.utc_jd)>0)
        loo=pd.DataFrame([check(d.drop(i)) for i in d.index])
        rows.append(dict(name=name,tic=d.tic.iloc[0],**check(d),omit_angle_max=loo.angle.max(),
                    omit_ratio_min=loo.ratio.min(),omit_ratio_max=loo.ratio.max()))
    a=pd.DataFrame(rows)
    print(a.round(4).to_string(index=False))
    a.to_csv(folder/'track_motion.csv',index=False,float_format='%.10g')


if __name__=='__main__':run()
