"""Compare the 2015 to 2026 solution to the anonymous observation archive."""
from four_to128_check import *
from xmm_prior import candidates,rows,Gravity
def run():
    b=pd.read_csv(dest/'TO128-observations.csv')
    z=pd.read_csv(dest/'TO128-initial.csv').iloc[0]
    g=Fit(b.utc,b.code,b.ra,b.dec,.17,epoch=z.epoch,limits=(49295.,61415.)).solve(z[cols].to_numpy(float))
    p=candidates(g,rows())
    print('inside',len(p))
    print(p.head(30).to_string(index=False))
if __name__=='__main__':run()
