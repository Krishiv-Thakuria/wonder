"""Plot measured astronomical arrays in local east/north coordinates with a common scale."""
from evidence_run import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from scipy.ndimage import map_coordinates
from subtract import mad

INK='#12233d'; TEAL='#0d766a'; AMBER='#ffbf51'; BLUE='#51def4'

def stamp(ax,arr,w,center,scale,mode,measured,old=None):
    grid=np.linspace(-scale,scale,241);de,dn=np.meshgrid(-grid,grid)
    x,y=w.all_world2pix(center[0]+de/3600/np.cos(np.deg2rad(center[1])),center[1]+dn/3600,0)
    crop=map_coordinates(arr,[y,x],order=1,cval=np.nan);crop-=np.nanmedian(crop);sd=mad(crop)
    ax.imshow(np.arcsinh(crop/max(sd,1.e-6)),origin='lower',extent=[scale,-scale,-scale,scale],cmap='gray',vmin=-1.95,vmax=3.75 if mode<2 else 2.7,interpolation='nearest')
    ax.add_patch(Circle((0,0),2.8,color=BLUE,lw=1.15,fill=False))
    if mode==2:
        e,n=offset(measured,center);ax.plot(e,n,marker='+',color=AMBER,ms=10,mew=1.4)
    if old is not None:
        e,n=offset(old,center);ax.plot(e,n,marker='x',color='#ff7a88',ms=7,mew=1.4)
    ax.set(xlim=(scale,-scale),ylim=(-scale,scale),xticks=[],yticks=[])
    ax.plot([scale-2,scale-7],[-scale+2]*2,color='white',lw=1.6)
    for spine in ax.spines.values():spine.set_visible(False)

def plot(rows,kind,filename):
    frames={r['filefracday']:r for r in loadjson('exposures.json')};table=predictions();N=len(rows);ht=2.18*N+1.65
    fig=plt.figure(figsize=(10,ht),facecolor='white'); fig.text(.047,1-.39/ht,'2022 OC   /   '+kind,fontsize=17,weight='bold',color=INK)
    fig.text(.047,1-.68/ht,'North up, east left. White bar 5″. Cyan circle at prediction (radius 2.8″). Amber cross at centroid.'+('  Pink × at JPL 1.' if kind!='Training' else ''),fontsize=9,color='#425572')
    for x,s in zip([.154,.375,.596],['ZTF science','Static template','Difference']):fig.text(x,1-1.085/ht,s,fontsize=11,color=INK,weight='bold',ha='center')
    for i,r in enumerate(rows):
        key=r['ff'];h=frames[key];test=not h['training'];c=[h['ra'],h['dec']];old=None
        if test:old=c;c=[float(table[key][k]) for k in ('pred_ra','pred_dec')]
        prod=ps1.products(h) if r.get('template')=='PS1' else difference(h);y=1-(1.2+2.18*i+2.10)/ht
        for j,arr in enumerate(prod[:3]):
            ax=fig.add_axes([.049+.221*j,y,.21,2.1/ht]);stamp(ax,arr,prod[4],c,25 if test else 15,j,[float(r['ra']),float(r['dec'])],old)
        def label(d,txt,size=10,weight='normal',color=INK):fig.text(.74,y+(1.77-d)/ht,txt,fontsize=size,color=color,weight=weight)
        label(0,h['obsdate'][:10],12,'bold');label(.27,h['obsdate'][11:19]+' UT   /   '+h['filtercode'][-1]+' band');label(.58,'Template  '+r.get('template','ZTF'));label(.85,'Peak S/N   %.1f'%float(r['sn']));label(1.12,'Offset   %.2f″'%float(r['err']),11,'bold',TEAL)
        if test:label(1.44,'JPL 1   %.2f″'%float(r['old_err']))
    fig.text(.05,.12/ht,'Exposure start times in UTC. Individual asinh stretches. ZTF / Caltech / IPAC and Pan-STARRS1 / STScI.',fontsize=8,color='#4c6076');fig.savefig(HERE/filename,dpi=146);plt.close(fig)

def figures():
    training=list(csv.DictReader((HERE/'training.csv').open()));rows=list(csv.DictReader((HERE/'measured.csv').open()))
    for template,kind,prefix in [('PS1','Held-out exposures','holdouts'),('ZTF','Frozen ZTF test','primary')]:
        hits=[r for r in rows if r['template']==template and r['status']=='hit']
        for i in range(0,len(hits),5):plot(hits[i:i+5],kind,f'{prefix}-{i//5+1}.png')
    for i,sub in enumerate((training[:6],training[6:])):plot(sub,'Training',f'training-{i+1}.png')
if __name__=='__main__':figures()
