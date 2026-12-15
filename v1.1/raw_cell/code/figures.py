"""Reproduce all 3 vector figures and 600 dpi TIFF/PNG images from MRQ-F3-2 results."""
from pathlib import Path
import numpy as np,pandas as pd,json,os
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch
from matplotlib.lines import Line2D
from PIL import Image
root=Path(__file__).resolve().parents[1]; dest=root/'figures';dest.mkdir(exist_ok=True)
def load(n):return pd.read_csv(root/'results'/(n+'.csv'))
pr,mix,src,raw,st=map(load,['primary_known_truth_results','mixture_continuum_results','source_conflict_results','source_replicates','stress_pooled'])
cfg=json.loads((root/'design.json').read_text())
sigs=list(cfg['signature_targets']);names=['T cell','Myeloid','Fibroblast']
blue,teal,grey,red,navy,ink,muted,grid,pale='#2466AC','#008373','#ADBFD3','#C84B28','#163B5D','#17354D','#425D72','#D5E0E8','#EDF4F8'
white='#FFFFFF';gold='#985E08'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':7.1,'text.color':ink,'axes.labelcolor':ink,'axes.linewidth':.6,
 'xtick.color':muted,'ytick.color':muted,'axes.edgecolor':'#9EB1BF','xtick.major.size':0,'ytick.major.size':0,
 'axes.spines.right':False,'axes.spines.top':False,'axes.spines.left':False,'axes.spines.bottom':False,
 'svg.fonttype':'none','svg.hashsalt':'MRQ-F3-2','pdf.fonttype':42,'ps.fonttype':42,'savefig.facecolor':white})
def rect(f,x,y,w,h,c):
 f.add_artist(Rectangle((x,y),w,h,transform=f.transFigure,fc=c,ec='none',zorder=0))
def txt(f,x,y,s,size=7.1,color=ink,weight='normal',ha='left',**kw):
 return f.text(x,y,s,fontsize=size,color=color,ha=ha,va='center',weight=weight,**kw)
def fig(h):
 f=plt.figure(figsize=(170/25.4,h/25.4));return f
def title(f,x,y,k,s):
 txt(f,x,y,k,11.4,navy,'bold');txt(f,x+.035,y,s,8.8,navy,'bold')
def line(f,y,x=.014,w=.971):
 rect(f,x,y,w,.0019,grid)
def save(f,name):
 fn=dest/name
 f.savefig(str(fn)+'.svg',metadata={'Date':None})
 f.savefig(str(fn)+'.pdf',metadata={'CreationDate':None,'ModDate':None})
 f.savefig(str(fn)+'.png',dpi=600)
 with Image.open(str(fn)+'.png') as im:
  im.convert('RGB').save(str(fn)+'.tif',compression='tiff_lzw',dpi=(600,600))
 plt.close(f)
def keys(f,xx,y,labels,colors,sz=7):
 for x,l,c in zip(xx,labels,colors):
  rect(f,x,y-.009,.0145,.018,c);txt(f,x+.021,y,l,sz)
def table(f,x,y,w,h,widths,head,rows,band=1,font=7.1,shade=None,left=(0,)):
 heights=h/(len(rows)+1);starts=np.cumsum([0]+widths)
 for i,row in enumerate([head]+rows):
  yy=y-heights*(i+1)
  rect(f,x,yy,w,heights,navy if i==0 else pale if (i-1)//band%2==0 else '#F9FBFD')
  for j,item in enumerate(row):
   xx=x+w*starts[j];ww=w*widths[j];col=white if i==0 else ink
   bg=None
   if i and shade:bg,col=shade(i-1,j,item,col)
   if bg:rect(f,xx+.001,yy+.001,ww-.002,heights-.002,bg)
   txt(f,xx+.008 if j in left else xx+ww/2,yy+heights/2,str(item),font-.25 if not i else font,col,
       'bold' if not i or bg else 'normal','left' if j in left else 'center')
 line(f,y-h,x,w)
def pctaxis(ax):
 ax.set_ylim(0,104);ax.set_yticks([0,25,50,75,100]);ax.grid(axis='y',color=grid,lw=.55);ax.set_axisbelow(True)
def stress(key):
 return st[(st.test==key)&(st.truth=='abundance')].sort_values('level')
def bar(ax,df,keys,cols,width=.62,annot=False):
 x=np.arange(len(df));bottom=np.zeros_like(x,dtype=float)
 for k,c in zip(keys,cols):
  n=df[k].to_numpy();height=n/df.n.to_numpy()*100
  ax.bar(x,height,width,bottom=bottom,color=c)
  for a,b,v,m in zip(x,bottom,height,n):
   if annot and 0<v<12:
    ax.text(a,b+v+1,str(int(m)),ha='center',va='bottom',color=ink,weight='bold',fontsize=6.7,clip_on=False)
   if annot and v>=12:
    ax.text(a,b+v/2,str(int(m)),ha='center',va='center',color=ink if c==grey else white,weight='bold',fontsize=7.2)
  bottom+=height
 assert np.allclose(bottom,100)
def main():
 f=fig(153)
 title(f,.012,.968,'A','Pseudobulk generation from baseline GSE246613 cells')
 for i,(x,a,b,c) in enumerate([(.015,'34 sample tracks','Two disjoint sets of 17','Three target lineages'),
    (.349,'Rank cells within lineage','Low and high tails of 30%','Seeded ordering of ties'),
    (.682,'40 samples per cohort','1,200 cells per sample','Sum raw counts, then score')]):
  rect(f,x,.812,.30,.118,pale);rect(f,x,.812,.004,.118,[blue,teal,navy][i])
  txt(f,x+.015,.906,a,7.7,navy,'bold');txt(f,x+.015,.87,b);txt(f,x+.015,.836,c)
  if i<2:f.add_artist(FancyArrowPatch((x+.300,.871),(x+.334,.871),arrowstyle='-|>',color=muted,mutation_scale=9,transform=f.transFigure))
 txt(f,.015,.778,'Generating amplitudes',7.2,navy,'bold')
 txt(f,.271,.778,'Abundance (1, 0)     •     State (0, 1)     •     Mixed (1, 1)     |     100 per signature and input',7)
 line(f,.747)
 title(f,.012,.714,'B','Primary route calls')
 title(f,.516,.714,'C','Abundance–state continuum')
 calls=['Abundance_call','State_call','Unresolved_call']
 bc=pr.groupby('truth')[calls].sum().loc[['abundance','state','mixed']].to_numpy()
 def shade(i,j,val,col):
  if j==0 or val==0:return None,col
  return ([blue,teal,grey][i],white if i!=2 else ink) if j==i+1 else ('#FBE8DE','#9B3E20')
 table(f,.015,.664,.465,.196,[.314,.25,.17,.266],['Input','Abundance','State','Unresolved'],
       [[v,*c] for v,c in zip(['Abundance','State','Mixed'],bc)],font=7.4,shade=shade)
 pc=bc[0,0]+bc[1,1];npure=bc[:2].sum();mc=bc[2,2];nm=bc[2].sum()
 txt(f,.017,.428,'Pure routes',7.1,navy,'bold');txt(f,.165,.428,f'{pc}/{npure} correct ({100*pc/npure:.1f}%)',7.2)
 txt(f,.017,.393,'Mixed input',7.1,navy,'bold');txt(f,.165,.393,f'{mc}/{nm} unresolved ({100*mc/nm:.1f}%)',7.2)
 keys(f,[.532,.711,.824],.668,['Abundance','State','Unresolved'],[blue,teal,grey],6.8)
 mixsum=mix.groupby('abundance_weight')[['n']+calls].sum()
 ax=f.add_axes([.604,.452,.376,.182]);pctaxis(ax)
 bar(ax,mixsum,calls,[blue,teal,grey],annot=True)
 ax.set_xticks(range(5),[f'{w:g}' for w in mixsum.index]);ax.set_ylabel('Calls (%)');ax.set_xlabel('Abundance weight w',labelpad=3)
 line(f,.355)
 title(f,.012,.322,'D','Source portability')
 keys(f,[.06,.256],.28,['Ordinary','Conflict'],[teal,red])
 ax=f.add_axes([.094,.080,.386,.181])
 ax.set_ylim(-.53,1.1);ax.set_yticks([-.5,0,.5,1]);ax.grid(axis='y',color=grid,lw=.5);ax.set_axisbelow(True)
 ax.axhline(cfg['portability_gate'],ls=(0,(3,2)),lw=.85,color=navy)
 ax.text(1,.72,'Gate  r = 0.80',ha='center',va='top',color=navy,fontsize=6.7)
 for j,name in enumerate(sigs):
  for c,(what,color) in enumerate([('normal',teal),('conflict',red)]):
   vals=raw[(raw.signature==name)&(raw.scenario==what)].r.to_numpy()
   x=j+(c-.5)*.35
   ax.scatter(x+np.random.default_rng(11+j*2+c).uniform(-.117,.117,len(vals)),vals,c=color,s=4.2,alpha=.52,edgecolor='none')
   ax.plot([x-.135,x+.135],[np.median(vals)]*2,c=ink,lw=1.05)
 ax.set_ylabel('Pearson r');ax.set_xlim(-.53,2.53);ax.set_xticks([0,1,2],names)
 txt(f,.016,.020,'50 paired replicates per signature. Bars show medians.',6.55,muted)
 title(f,.516,.322,'E','Pure abundance under stress')
 keys(f,[.526,.663,.838],.28,['Correct','Unresolved','Opposite'],[blue,grey,red],6.8)
 data=[('annotation_error',0,'0% error'),('annotation_error',.1,'10% error'),('annotation_error',.2,'20% error'),
  ('cell_number',150,'150 cells'),('donor_number',6,'6 tracks'),('depth_downsampling',.1,'10% depth')]
 ax=f.add_axes([.651,.08,.322,.181]);y=np.arange(len(data))
 dd=pd.concat([stress(k).loc[lambda q:q.level==v] for k,v,label in data])
 ax.set_yticks(y,[label for k,v,label in data]);ax.set_xlim(0,100);ax.set_xticks([0,25,50,75,100]);ax.set_ylim(len(y)-.5,-.5)
 left=np.zeros(len(y))
 for k,col in zip(['correct_rate','unresolved_rate','opposite_error_rate'],[blue,grey,red]):
  a=dd[k].to_numpy()*100;ax.barh(y,a,.71,left=left,color=col);left+=a
 ax.set_xlabel('Calls (%)',labelpad=3)
 save(f,'Fig3_GPB_4')
def s9():
 f=fig(136)
 title(f,.012,.963,'a','Route calls by target lineage')
 title(f,.568,.963,'b','Abstention across mixtures')
 def shade(i,j,val,col):
  if j<2 or val==0:return None,col
  return ([blue,teal,grey][j-2],white if j!=4 else ink) if i%3==j-2 else ('#FBE8DE','#9B3E20')
 table(f,.015,.916,.517,.432,[.23,.24,.20,.12,.21],['Target','Input','Abund.','State','Unres.'],
 [[names[i//3] if i%3==0 else '',v.truth.capitalize(),v.Abundance_call,v.State_call,v.Unresolved_call] for i,v in enumerate(pr.itertuples())],3,7.1,shade,(0,1))
 txt(f,.015,.453,'Each row summarizes 100 paired replicates.',6.8,muted)
 ax=f.add_axes([.66,.566,.318,.289]);pctaxis(ax)
 for j,(c,s,m) in enumerate(zip([blue,red,teal],sigs,['o','s','^'])):
  d=mix[mix.signature==s];ax.plot(d.abundance_weight,d.Unresolved_call/d.n*100,marker=m,color=c,ms=4.3,lw=1.36,mec='white',mew=.45,clip_on=False)
 ax.set_ylim(-4,104);ax.set_xticks([0,.25,.5,.75,1],['0','0.25','0.5','0.75','1']);ax.set_ylabel('Unresolved (%)')
 ax.set_xlabel('Abundance weight w');ax.set_xlim(-.03,1.03)
 for x,c,name,m in zip([.582,.702,.842],[blue,red,teal],names,['o','s','^']):
  f.add_artist(Line2D([x],[.902],marker=m,color=c,ms=4.4,transform=f.transFigure));txt(f,x+.012,.902,name,6.7)
 txt(f,.584,.453,'25 replicates per signature and weight.',6.8,muted)
 line(f,.419)
 title(f,.012,.374,'c','Six-source portability under paired resampling')
 data=[[v[0],f'{v[1]:.3f}',f'{v[7]}/{v[6]}',v[3] if v[3]!='B' else 'B cell',f'{v[5]:.3f}'.replace('-','−'),f'{v[8]}/{v[6]}'] for v in src.to_numpy()]
 table(f,.015,.327,.965,.237,[.282,.143,.136,.158,.14,.141],['Signature','Ordinary\nmedian r','Ordinary\nr ≥ 0.80','Alternative\nsource','Conflict\nmedian r','Conflict\nr < 0.80'],data,font=7.05)
 txt(f,.016,.048,'Targets are listed in the same order as in panel a. Only the target and alternative sources were perturbed in cohort 2.',6.8,muted)
 save(f,'Supplementary_Fig9_GPB_5')
def s10():
 f=fig(149)
 keys(f,[.018,.264,.542],.966,['Abundance correct','Abundance unresolved','Abundance opposite'],[blue,grey,red],6.95)
 f.add_artist(Line2D([.817,.844],[.966,.966],marker='D',color=teal,ms=3,transform=f.transFigure))
 txt(f,.856,.966,'State correct',6.95)
 line(f,.93)
 for i,(key,name,unit) in enumerate([('annotation_error','Lineage-label error','Error (%)'),('donor_number','Sample tracks','Tracks per cohort'),('depth_downsampling','Count downsampling','UMIs retained (%)'),('cell_number','Pseudobulk size','Cells per sample')]):
  col=i%2; row=i//2;x=.014+.497*col;y=.889-.451*row
  title(f,x,y,'abcd'[i],name)
  d=stress(key);n=int(d.n.iloc[0]);v=st[(st.test==key)&(st.truth=='state')].sort_values('level')
  assert (d.level.values==v.level.values).all()
  xp=np.arange(len(d));ax=f.add_axes([x+.097,y-.255,.364,.202])
  pctaxis(ax);ax.set_ylim(0,106)
  bar(ax,d,['n_correct','n_unresolved','n_opposite'],[blue,grey,red],.61)
  ax.plot(xp,v.correct_rate.values*100,color=teal,marker='D',ms=4,mec=white,mew=.5,lw=1.1)
  ax.set_xticks(xp,[f'{q*(100 if i in (0,2) else 1):g}' for q in d.level])
  ax.set_ylabel('Calls (%)');ax.set_xlim(-.5,len(xp)-.5)
  txt(f,x+.281,y-.308,unit,7.15,ink,'normal','center')
  for k,(field,color,label) in enumerate([('n_correct',blue,'Correct'),('n_unresolved',ink,'Unresolved'),('n_opposite',red,'Opposite')]):
   yc=y-.345-k*.027
   if k%2==0:rect(f,x,yc-.0135,.466,.026,pale)
   txt(f,x+.002,yc,label,6.5,color)
   for j,a in enumerate(d[field]):txt(f,x+.097+.364*(j+.5)/len(d),yc,str(a),6.7,color,'bold' if k==2 and a else 'normal','center')
 
 save(f,'Supplementary_Fig10_GPB_5')
if __name__=='__main__':main();s9();s10()
