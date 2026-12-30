"""Where the strongest isolated signals went when the flux was remeasured."""
from reextract import *

NOTES={404156391:'HIP 96515 A eclipses',
41831549:'strong pointing dependence',
22868366:'recurring eclipse near TIC 22868360',
392508661:'sky crossed by (847) Agnia',
33003331:'removed by median sky estimate',
60040774:'known eclipsing TIC 60040774',
24980421:'known eclipsing MGAB-V3777',
872529354:'off-center eclipse near TIC 44691315',
1615173317:'sensitive to sky subtraction',
119176451:'near (3366) Godel crossing',
54837553:'near (11726) Edgerton crossing',
1817452794:'near (945) Barcelona crossing',
766185507:'extreme crowding, origin uncertain',
163648025:'offset toward Gaia eclipsing star',
1521612233:'strong pointing dependence',
146251691:'strong pointing dependence'}


def report():
    d,lc=study()
    d['interpretation']=d.tic.map(NOTES)
    d.to_csv(RESULT/'pixels.csv',index=False,float_format='%.10g')
    fig,ax=plt.subplots(2,2,figsize=(12,6.3),dpi=145,sharex='col')
    fig.subplots_adjust(top=.75,bottom=.17,left=.084,right=.97,hspace=.16,wspace=.19)
    fig.text(.052,.901,'A false alarm in four minutes',weight='bold',color=INK,fontsize=22)
    fig.text(.052,.837,'One dip vanishes with a different sky estimate. A second tracks the telescope’s pointing.',color=INK,fontsize=12)
    for j,(tic,field,caption) in enumerate([(33003331,'med','New sky estimate'),(41831549,'lin','After pointing correction')]):
        q=lc[tic]
        radius=[36,58][j]
        q=q[abs(q.minutes)<=radius]
        width=d[d.tic==tic].iloc[0].minutes
        for i,c in enumerate(['sap',field]):
            a=ax[i,j]
            v=q[c]-q.loc[q.side,c].mean()
            a.plot(q.minutes,v,'.-',color=TEAL if i else ORANGE,ms=5,lw=1.1)
            a.axhline(0,lw=.8,ls='--',color=INK,alpha=.5)
            a.axvspan(-width/2,width/2,color=ORANGE,alpha=.10)
            a.spines[['top','right']].set_visible(False)
            a.set(xlim=(-radius,radius),ylim=(-65,52))
            a.text(.03,.86,caption if i else 'Published aperture flux',transform=a.transAxes,color=INK,fontsize=10)
            if not j:a.set_ylabel('Change (electrons / s)')
        ax[0,j].set_title('TIC '+str(tic),loc='left',color=INK,weight='bold')
        ax[1,j].set_xlabel('Minutes from flagged event')
    fig.text(.05,.035,'Shading marks the window that triggered the search. The pointing model was trained outside each event and its comparison windows.',fontsize=10,color=INK)
    fig.savefig(RESULT/'sky_pointing.png')


if __name__=='__main__':report()
