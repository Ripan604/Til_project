"""Expected errors from four-category aggregate mass and rank sums. Never edit observed grades."""
from sources import clinical,OUT
from scipy.stats import rankdata
import pandas as pd,numpy as np
def corr(f,u,sx,M):
    # f = category mass. u = total centred rank of X in each category.
    w=f@M
    ym=np.cumsum(w,axis=1)-.5*w-.5*w.sum(axis=1,keepdims=True)
    return np.sum((u@M)*ym,axis=1)/np.sqrt(sx*np.sum(w*ym**2,axis=1))
def run():
    d=clinical()
    x,s,e=d[['TIL_pct','stromal_grade','TIL_grade']].to_numpy().T
    r=np.random.default_rng(25122602)
    index=np.vstack([np.arange(len(x)),r.integers(0,len(x),size=(10000,len(x)))])
    a=rankdata(x[index],axis=1);a-=a.mean(1,keepdims=True);sx=np.sum(a*a,axis=1)
    vals={}
    I=np.eye(4)
    up=I[[1,2,3,3]];dn=I[[0,0,1,2]]
    states={'up':up,'down':dn,'symmetric':(up+dn)/2}
    grid=np.arange(11)/20
    matrices=[]
    for key,y in [('S',s),('E',e)]:
        yy=y[index]
        f=np.stack([(yy==j).sum(1) for j in range(4)],axis=1)
        u=np.stack([((yy==j)*a).sum(1) for j in range(4)],axis=1)
        for cname,T in states.items():
            for q in grid:
                M=(1-q)*I+q*T
                assert np.allclose(M.sum(1),1)
                if key=='S':
                    for j,row in enumerate(M):matrices.append([cname,q,j,*row])
                vals[key,cname,q]=corr(f,u,sx,M)
    rows=[]
    for cs in states:
        for ce in states:
            for qs in grid:
                for qe in grid:
                    v=vals['S',cs,qs]-vals['E',ce,qe]
                    lo,hi=np.percentile(v[1:],[2.5,97.5])
                    rows.append((cs,ce,qs,qe,v[0],lo,hi))
    df=pd.DataFrame(rows,columns='S_channel E_channel qS qE gap low high'.split())
    assert len(df)==1089 and abs(df.gap.iloc[0]-.14602331535136784)<1.e-12
    df.to_csv(OUT/'error_grid.csv',index=False)
    pd.DataFrame(matrices,columns='channel q source to0 to1 to2 to3'.split()).to_csv(OUT/'transition.csv',index=False)
    cut=[]
    for k in ['S','E']:
        other='S' if k=='E' else 'E'
        for name in states:
            z=df[(df[k+'_channel']==name)&(df['q'+other]==0)&(df[other+'_channel']=='symmetric')]
            first=lambda m: z.loc[z[m]<=0,'q'+k].min()
            cut.append([k,name,first('low'),first('gap'),z.gap.iloc[-1],z.low.iloc[-1],z.high.iloc[-1]])
    table=pd.DataFrame(cut,columns='affected channel first_low_le_zero first_gap_le_zero D_at_050 lo hi'.split())
    table.to_csv(OUT/'error_limits.csv',index=False)
    print(table.to_string(index=False))
if __name__=='__main__':run()
