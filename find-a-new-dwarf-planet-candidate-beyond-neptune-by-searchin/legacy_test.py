"""Offset tests for the fixed path on independent DR10 single visits."""
from legacy import frames,score,request
from decam import subset
from sky import DATA,norm
from pixels import mad
import pandas as pd,numpy as np
def run():
    archive=pd.read_csv(DATA/'legacy.csv')
    rows=archive[archive.target].drop_duplicates('exp').reset_index(drop=True)
    d=subset().set_index(subset().id.str.split('_ooi').str[0])
    grid=np.mgrid[-11:12,-11:12].reshape(2,-1).T*4
    grid=np.vstack([[0,0],grid[norm(grid)>14]])
    values=[]
    for row in rows.itertuples():
        r=d.loc[row.tag]
        p=request(row.tag,r.pred_ra,r.pred_dec)
        frame=next(f for f in frames(p) if f[0]['expnum']==row.exp)
        z=score(frame,[r.pred_ra,r.pred_dec],grid)
        if abs(z[0]-row.sn)>.001:raise ValueError('changed flux')
        values.append(z)
    z=np.asarray(values)
    w=10**(.4*(rows.cal.values-np.where(rows.band.values=='g',24.1,23.)))/rows.err.values
    def test(keep):
        signal=np.clip(z[keep],-4,4)
        sites=np.all(np.isfinite(signal),axis=0)
        weights=w[keep]
        stack=weights@signal[:,sites]/norm(weights)
        val=(stack[0]-np.median(stack[1:]))/mad(stack[1:])
        print('n, score, as high, sites',sum(keep),round(val,3),sum(stack[1:]>=stack[0]),len(stack)-1)
    print(rows[['exp','band','mjd','sn','mag']].round(3).to_string(index=False))
    print('all');test(w>0)
    print('excluding 857769');test(rows.exp.values!=857769)
    for b in ['g','i']:
        sel=rows.band.values==b
        if not sel.any():continue
        print('band',b);test(sel)
        y=rows[sel]
        scale=10**(-.4*(y.cal-22.5))
        weight=1/(scale*y.err)**2
        flux=np.average(y.flux*scale,weights=weight)
        print('approximate magnitude, formal random error',22.5-2.5*np.log10(flux),1.086/(flux*np.sqrt(weight.sum())))
    print('drop one at a time')
    for i in range(len(rows)):test(np.arange(len(rows))!=i)
if __name__=='__main__':run()
