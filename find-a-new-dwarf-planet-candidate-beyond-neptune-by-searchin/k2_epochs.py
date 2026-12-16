"""Test alternative X05 weights and examine absolute offsets on separately processed K2 intervals."""
from k2_na6test import *
def compare(parts,save=False):
    sols=pd.read_csv(alias/'solutions.csv')
    rows=[]
    for label in parts:
        data=read_maps(label)
        tracks=directions(data,sols)
        direct=fixed(data,tracks)
        mid=sols.index[sols.err==.1][0]
        xy=tracks[:,mid:mid+1]
        grid=np.arange(-3.,3.05,.125)
        off=np.stack(np.meshgrid(grid,grid),axis=-1).reshape(-1,2)
        score,count,_,_=fixed(data,xy+off[None])
        best=score.argmax()
        print(label,'scores',direct[0].round(3),'at weights',sols.err.to_list(),
              'peak offset',off[best],round(score[best],3),flush=True)
        row=dict(group=label,n=len(tracks),start=data['t'].min(),end=data['t'].max(),
                  peak=score[best],dx=off[best,0],dy=off[best,1])
        for j,r in sols.iterrows():
            row[f's{r.err:g}']=direct[0][j]
            row[f'n{r.err:g}']=direct[1][j]
        rows.append(row)
    if save:pd.DataFrame(rows).to_csv(alias/('offsets-'+parts[-1]+'.csv'),index=False)
    return pd.DataFrame(rows)
if __name__=='__main__':
    compare([k for k in sys.argv[1:] if k!='--save'],'--save' in sys.argv)
