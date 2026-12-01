from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.cluster.hierarchy import linkage, dendrogram
from scipy.spatial.distance import pdist
import scipy

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'output'
OUT.mkdir(exist_ok=True)
raw = pd.read_csv(ROOT / 'data/colony_diameters.csv')
assert not raw.duplicated(['pathogen','isolate','replicate']).any()
assert raw.groupby(['pathogen','isolate']).size().eq(3).all()
assert raw.diameter_cm.notna().all() and raw.diameter_cm.ge(0).all()
pathogens = raw.pathogen.unique().tolist()
means = raw.groupby(['isolate','pathogen']).diameter_cm.mean().unstack().reindex(columns=pathogens)
control = means.loc['Control']
assert control.gt(0).all()
mat = (1 - means.drop(index='Control').div(control, axis=1))*100
assert mat.shape == (11,7) and mat.notna().all().all()
assert ((mat>=0)&(mat<=100)).all().all()
Z = linkage(pdist(mat.to_numpy(), metric='euclidean'), method='average', optimal_ordering=True)
# Rotate entire tree if necessary, without changing clustering.
d = dendrogram(Z, no_plot=True)
if mat.iloc[d['leaves'][0]].mean() < mat.iloc[d['leaves'][-1]].mean():
    Z[:,[0,1]] = Z[:,[1,0]]
d = dendrogram(Z, no_plot=True)
ordered = mat.iloc[d['leaves']]
ordered.to_csv(OUT/'inhibition_percent.csv', float_format='%.10f')
means.to_csv(OUT/'mean_diameters_cm.csv')
pd.DataFrame(Z,columns=['child_1','child_2','distance','n_leaves']).to_csv(OUT/'linkage.csv',index=False)
(OUT/'cluster_order.txt').write_text('\n'.join(ordered.index)+'\n')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42})
fig = plt.figure(figsize=(9.4,7.1))
axd = fig.add_axes([.035,.26,.17,.67])
ax = fig.add_axes([.205,.26,.65,.67])
cax = fig.add_axes([.92,.40,.018,.42])
dendrogram(Z,orientation='left',ax=axd,no_labels=True,link_color_func=lambda _: '#333333')
axd.invert_yaxis(); axd.axis('off')
im=ax.imshow(ordered, cmap='RdBu_r',vmin=0,vmax=100,aspect='auto',interpolation='nearest')
ax.set_xticks(range(7),pathogens,rotation=45,ha='right',rotation_mode='anchor',fontstyle='italic')
ax.get_xticklabels()[0].set_text('')
ax.set_xticklabels([r'$\it{Rhizoctonia}$ sp.']+pathogens[1:],rotation=45,ha='right',rotation_mode='anchor')
for label in ax.get_xticklabels()[1:]: label.set_fontstyle("italic")
ax.set_yticks(range(11),ordered.index); ax.yaxis.tick_right(); ax.tick_params(length=0,pad=5)
for i in range(11):
 for j in range(7):
  v=ordered.iloc[i,j]; rgba=im.cmap(im.norm(v)); lum=sum(a*b for a,b in zip(rgba[:3],[.2126,.7152,.0722])); ax.text(j,i,f'{v:.1f}',ha='center',va='center',color='white' if lum<.48 else '#202020',fontsize=10)
ax.set_xticks(np.arange(-.5,7,1),minor=True); ax.set_yticks(np.arange(-.5,11,1),minor=True); ax.grid(which='minor',color='white',linewidth=.6); ax.tick_params(which='minor',bottom=False,left=False,right=False)
for s in ax.spines.values(): s.set_visible(False)
cb=fig.colorbar(im,cax=cax,ticks=[0,25,50,75,100]); cb.set_label('Growth inhibition (%)')
for ext in ['pdf','png','svg','tiff']: fig.savefig(OUT/f'Figure_2_heatmap.{ext}',dpi=600 if ext=='tiff' else 300,bbox_inches='tight',pad_inches=.12)
print(ordered.round(1).to_string())
print('Versions:',np.__version__,pd.__version__,scipy.__version__,matplotlib.__version__)
