"""Post-score checks on seeing, temporal overlap and calibration at Mon-21."""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from modulation import PERIOD,fit,wave
from common import OUT
from blink import write_csv


def checks():
    v=pd.read_csv(OUT/"visits21.csv")
    img=pd.read_csv(OUT/"phase_photometry.csv")
    z=pd.read_csv(OUT/"phase_frames.csv")
    q=img[img.radius==2.5].merge(z[["date","obsjd","airmass"]],on="date",validate="one_to_one")
    rows=[]
    for year,g in q.groupby("year"):
        f=g.flux.to_numpy()
        t=g.obsjd.to_numpy()-2457000
        selected=(g.group=="high").to_numpy()
        # Difference of means with additive linear terms for seeing and airmass.
        X=np.column_stack([np.ones(len(f)),selected,g.seeing,g.airmass])
        adjusted=np.linalg.lstsq(X,f,rcond=None)[0][1]
        s=v[v.year==year]
        for gap in [0,.5,1,2,3]:
            dist=np.abs(s.t.to_numpy()[:,None]-t).min(axis=1)
            keep=s[dist>gap]
            model=fit(keep,PERIOD[21])
            pred=wave(t,PERIOD[21],model)
            pairs=pred[selected,None]-pred[None,~selected]
            rows.append(dict(year=year,gap=gap,used=len(keep),excluded=len(s)-len(keep),
                             modeled_diff=np.median(pred[selected])-np.median(pred[~selected]),
                             predicted_wins=(pairs>0).sum(),rho=spearmanr(pred,f).statistic,
                             adjusted_mean_diff=adjusted))
    print(write_csv(rows,"phase_audit").round(4).to_string(index=False))


if __name__=="__main__":
    checks()
