"""Sensitivity of the smallest projected extent to physical assumptions."""
from optimize_pass import *
from contextlib import redirect_stdout
import io
def sweep(count):
    for mass in [.3,.5,.75,1.,1.5,2.,3.]:
        for limit in [350,500,750,1000]:
            log=io.StringIO()
            with redirect_stdout(log):run(count,mass,limit)
            a=np.loadtxt(io.StringIO(log.getvalue()))
            b=a[(a[:,2]==0)&(a[:,3]>-1e-5)]
            if not len(b):
                print('no convergence',mass,limit,flush=True)
                continue
            row=b[b[:,4].argmin()]
            x=row[5:12]
            def point(t,m,d):return simulate(x[1:5],x[0]*.66743,t,m,d,offset=x[5:7]*100)
            check=np.r_[point(DT,rot,D2),point(tj,jmat,dj),point(augt,augm,augd),point(delta,mat,dist)]
            err=max(abs(check-row[13:]))
            print('best',mass,limit,len(b),len(a),round(err,4),*row,flush=True)
if __name__=='__main__':sweep(int(sys.argv[1]))
