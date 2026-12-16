"""Differential flux calibration of the moving signal in the original K2 images."""
from k2_486 import *
def measure(label,widths=(.56,.69,.84)):
    keys1=pd.read_csv(lead/f'{label}.csv')['index'].to_list()
    f=Field(rect=cut,paths=[root/f'{k}.npz' for k in keys1],curve=spline())
    z=pd.read_csv(lead/'paths.csv')
    xy=coords(f,z,spline())
    center=xy[:,0]
    npc={'A':10,'B':9}[label]
    rows=[]
    for j,width in enumerate(widths):
        for rate in [0.,-4.,-8.,-12.,-16.,-24.,-32.]:
            if stop():raise SystemExit
            if rate==0 and j:
                rows.append(dict(rows[0],width=width))
                continue
            cube=f.a if not rate else f.inject(center[:,None],np.array([rate]),width=width)
            p,q,diag=process(cube,npc)
            response,count,signal,wt=sample(p,q,xy)
            rows.append(dict(sample=label,width=width,removed=-rate,response=response[0],n=count[0],
                       far=response[-1],mid=response[4]))
            print(label,width,rate,round(response[0],3),count[0],round(response[-1],3),flush=True)
    return pd.DataFrame(rows)

def summary(data):
    for group,x in data.groupby(['sample','width']):
        b=x.sort_values('removed')
        print(group,flush=True)
        for k in ['response','mid','far']:
            r=b[k].to_numpy()
            if r[-1]>0 or not np.all(np.diff(r)<0):
                print(k,'nonlinear',r.round(2));continue
            y=np.interp([-1.,0.,1.],-r,b.removed)
            print(k,'rate',y.round(2),'Kp proxy (ZP=25.15)',round(25.15-2.5*np.log10(y[1]),3))
if __name__=='__main__':
    if '--measure' in sys.argv:
        a=pd.concat([measure(label) for label in 'AB'],ignore_index=True)
        a.to_csv(lead/'calibration.csv',index=False)
    summary(pd.read_csv(lead/'calibration.csv'))
