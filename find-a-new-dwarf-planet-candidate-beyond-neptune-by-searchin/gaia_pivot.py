"""Use any one Gaia transit as an anchor for two isolated Earth-based visits."""
from gaia_transit import *
from pivot import Pivot,library,visits
from sky import DATA
import json


def sample():
    q=read(False)
    q['code']='500'   # Initial placeholder, replaced by Gaia in model()
    q['hours']=.01
    q['mag']=(q.mag+.35).fillna(20.65)
    q['vx']=q['vy']=0.
    q['err']=5.
    q['rmin']=27.
    q['rmax']=405.
    q['orig']=-1
    inp=DATA/'pivot'/'selected.csv'
    d=pd.read_csv(inp,dtype={'code':str,'name':str},keep_default_na=False) if inp.exists() else visits()
    return pd.concat([q,d],ignore_index=True),len(q)


def model(q,n):
    m=Pivot(q,maglim=6.,gate=4.)
    m.fn=library()
    m.buffer=np.empty(300000,dtype='i8')
    m.trials=0
    # Position comes directly from spacecraft at each CCD crossing.
    # The very loose rate tolerance at Gaia makes Earth's velocity adequate.
    m.o[:n]=q.iloc[:n][['x_gaia','y_gaia','z_gaia']].values
    return m


def seek(q,m,j,n):
    k=m.pairs(j,2.)
    k=k[k>=n]
    # Gaian direction forms the tangent plane even when the other two
    # visits are both earlier or later. Retain just one time ordering.
    a=[]
    for z in m.screen(j,k,k):
        i,b=z['i'],z['k']
        if m.t[b]-m.t[i]>2. and max(m.t[b],m.t[j])-min(m.t[i],m.t[j])>350.:
            a.append(z)
    return a,len(k)


def run():
    d,n=sample()
    print('Gaia',n,'other',len(d)-n,flush=True)
    m=model(d,n)
    a=[]
    count=0
    total=0
    t=time.monotonic()
    for j in range(n):
        if j%100==0:
            if (ROOT/'halt').exists() or (store/'stop').exists():return
            print('processed',j,'trials',m.trials,'seeds',len(a),'seconds',round(time.monotonic()-t,1),flush=True)
        z,num=seek(d,m,j,n)
        a.extend(z)
        count+=num
        total+=num*(num-1)//2
    print('pairs',count,'unique combinations before date cuts',total,'seeds',len(a),m.counts,flush=True)
    pd.DataFrame(a,columns=['i','j','k','epoch','loss','sep','H','x','y','z','vx','vy','vz']).to_csv(store/'triples.csv.gz',index=False)
    (store/'counts.json').write_text(json.dumps(dict(transits=n,other=len(d)-n,pairs=count,combinations=total,seeds=len(a))))


if __name__=='__main__':run()
