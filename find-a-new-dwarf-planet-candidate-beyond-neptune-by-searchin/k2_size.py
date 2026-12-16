"""Conditional size scale for trial 486. No albedo, color or distance has been measured."""
from k2_486 import lead,pd,np
def table():
    x=pd.read_csv(lead/'calibration.csv')
    rates=[]
    for _,a in x[np.isclose(x.width,.69)].groupby('sample'):
        a=a.sort_values('removed')
        rates.append(np.interp(0.,-a.response,a.removed))
    kp=25.15-2.5*np.log10(np.mean(rates))
    print('rate per sample',rates,'approximate Kp',kp)
    z=pd.read_csv(lead/'paths.csv')
    examples=[]
    # Treat the net difference between estimated Kp and zero-phase apparent V
    # as an unknown. Values are examples and do not bracket all possibilities.
    for delta in [-.25,0.,.25,.5]:
        b=z[['rho','r','inc','q']].copy()
        b['V0_minus_Kp']=delta
        b['H']=kp+delta-5.*np.log10(b.r*b.rho)
        scale=1329.*10.**(-.2*b.H)
        for p in [.04,.08,.14]:
            b[f'D_{round(100*p)}']=scale/np.sqrt(p)
        b['max_albedo_400']=(scale/400.)**2
        examples.append(b)
    return pd.concat(examples,ignore_index=True)
if __name__=='__main__':
    import sys
    a=table()
    print(a[a.V0_minus_Kp==0].round(3).to_string(index=False))
    if '--save' in sys.argv:a.to_csv(lead/'conditional.csv',index=False)
