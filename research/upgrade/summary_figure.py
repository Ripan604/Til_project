"""Matched contrasts and exploratory subgroup comparison. Aggregate data only."""
from figures import *
base=read('../extension/stats/original_contrasts').iloc[:2]
alt=read('../replication/results/contrasts').set_index(read('../replication/results/contrasts').columns[0])
msi=read('../extension/clinical/contrasts').iloc[:2]
site=__import__('json').loads((u/'structure/results/heterogeneity.json').read_bytes())
records=[('Published codes',392,*base.iloc[0,3:6]),('Mild and moderate merged',392,*base.iloc[1,3:6])]
for name,key in zip(['Saltz whole tissue','Zhang whole tissue','Zhang tumour only','Zhang stromal density'],['TIL_pct','regional','restricted','sTIL']):
    records.append((name,324,*alt.loc[key+'_difference',['point','lo','hi']]))
for j,k in enumerate(['MSI-high','Microsatellite stable']):records.append((k,msi.n[j],*msi.iloc[j,3:6]))
records.append(('Site-weighted mean',site['n_covered'],site['estimate'],site['HK']['lower'],site['HK']['upper']))
fig=plt.figure(figsize=(7.05,3.19))
a=fig.add_axes([.39,.18,.38,.716])
a.set(ylim=(9.65,-.69),xlim=(-.31,.31),xlabel='Stromal minus epithelial rank correlation',xticks=np.arange(-3,4)*.1,yticks=[])
a.axvline(0,c='#717f8a',ls='--',lw=.9)
for j,word in zip([-1.01,-.087,1.054],['Measurement or population','n','Estimate (95% interval)']):
    a.text(j,1.06,word,transform=a.transAxes,weight='bold',ha='right' if word=='n' else 'left')
for i,(label,n,v,lo,hi) in enumerate(records):
    y=[0,1,2.45,3.45,4.45,5.45,6.9,7.9,9.35][i]
    c=[teal,teal,ink,ink,ink,ink,wine,wine,gold][i]
    if i in [2,6,8]:a.plot([-1.01,1.60],[y-.725]*2,c='#cbd5d9',lw=.7,transform=a.get_yaxis_transform(),clip_on=False)
    a.plot([lo,hi],[y,y],lw=1.7,c=c)
    a.scatter(v,y,color=c,s=33,marker=['D','o','s','s','s','s','^','^','D'][i],edgecolor='white',lw=.6,zorder=3)
    for x,message in [(-1.01,label),(-.087,str(n)),(1.054,f'{v:.3f} ({lo:.3f} to {hi:.3f})'.replace('-','−'))]:
        a.text(x,y,message,va='center',transform=a.get_yaxis_transform(),ha='right' if x<0 and x>-.1 else 'left',weight='bold' if i==0 else 'normal',color=c)
a.tick_params(length=2,pad=3)
save(fig,'summary')
