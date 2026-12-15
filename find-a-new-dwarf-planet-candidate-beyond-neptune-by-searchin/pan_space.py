"""Test whether TESS can place independent limits on long PS1 solutions."""
from pan_review import out,Fit,states,site,pd,np,vec,norm,AS
from tess_access import sectors,paused


def predict(i,k,t):
    w=out/f'{i:03d}'
    a=pd.read_csv(w/f'pan-{i}-{k}-timestamps.csv')
    r=pd.read_csv(w/f'pan-{i}-{k}-state.csv').iloc[0]
    a=a[a.used]
    g=Fit(a.mjd.values,site,a.ra.values,a.dec.values,.25,epoch=r.epoch,limits=(54500.,61600.)).solve(r[states].values.astype(float))
    rd,cov,rho=g.predict(t,'500')
    return rd,np.sqrt(np.linalg.eigvalsh(cov)[:,1]),rho


def run():
    for i,k,first in [(89,0,58450.),(89,6,58450.),(70,0,58450.)]:
        if paused():return
        t=first+np.arange(8)*365.25
        z,s,rho=predict(i,k,t)
        print(i,k,z[[0,-1]],np.round(s,2),np.round(rho,2),flush=True)
        for a,b in z[[0,-1]]:
            q=sectors(round(float(a),5),round(float(b),5))
            print('coverage',i,k,a,b,[x['sectorName'] for x in q],flush=True)


if __name__=='__main__':run()
