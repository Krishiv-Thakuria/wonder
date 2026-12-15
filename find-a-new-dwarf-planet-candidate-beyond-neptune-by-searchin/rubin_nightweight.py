"""Check whether dense seasons receive too much influence in an archive fit."""
from rubin_seasons import *
from orbit import Fit

def run(label='2025 ND497'):
    o,g=combine(label)
    years=np.array([u.year for u in Time(o['mjd'],format='mjd').datetime])
    year=int(years.min())
    mjd=o['mjd']
    date=mjd.astype(int)
    keys,ix,n=np.unique(date,return_inverse=True,return_counts=True)
    sigma=np.where(o['code']==b'X05',.15,.20)
    def model(mask,alpha):
        w=sigma[mask]*np.sqrt(1.+alpha*(n[ix[mask]]-1))
        z=o[mask]
        return Fit(z['mjd'],z['code'],z['ra'],z['dec'],w,epoch=g.epoch,
                   limits=(mjd.min()-10.,mjd.max()+10.)).solve(g.state)
    train=(years!=year)
    for alpha in (0.,.5,1.):
        first=model(train,alpha)
        delta,err=offsets(first,o[~train])
        h=model(train|(date==keys[0]),alpha)
        rest=(~train)&(date>keys[0])
        extrap,sig=offsets(h,o[rest])
        print('share',alpha,'omitted earliest year max',max(delta),'formal',max(err),'later visits',sum(rest),
              'after one night',max(extrap),'rms',np.mean(extrap**2)**.5,flush=True)
        h=model(np.ones(len(o),bool),alpha)
        print('all rms',h.rms,'distance',elements(h.state)['r'],'epoch',h.epoch,flush=True)
if __name__=='__main__':run()
