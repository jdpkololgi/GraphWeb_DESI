"""Galaxy-weighted posterior wedge, not an interpolated tidal field."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import json
root=Path('/pscratch/sd/d/dkololgi/graphweb_desi/catalogs/loa_v2_recovery_62254230')
out=Path(__file__).resolve().parents[2]/'docs/figures/loa_v2_wedge'
out.mkdir(parents=True,exist_ok=True)
ra=[];zz=[];pp=[]
for f in sorted(root.glob('part*/NGC_rows.npy')):
    a=np.load(f,mmap_mode='r');k=(a['RA']>=110)&(a['RA']<170)&(a['DEC']>=21)&(a['DEC']<24)&a['SUPPORTED']
    ra.extend(a['RA'][k]);zz.extend(a['Z'][k]);pp.extend(a['P_WEB'][k])
assert len(list(root.glob('part*/NGC_rows.npy')))==16
ra=np.array(ra);z=np.array(zz);p=np.array(pp);assert np.allclose(p.sum(1),1)
colors=['#5371ae','#e1c676','#ee8745','#cb72ac'];plt.style.use('dark_background')
counts={}
for low,tag in [(.15,'matched'),(.01,'full')]:
    k=(z>=low)&(z<.55);counts[tag]=int(k.sum());rb=np.linspace(110,170,121);zb=np.linspace(low,.55,round((.55-low)/.005)+1)
    th=lambda r:np.deg2rad((r-140)*np.cos(np.deg2rad(22.5)))
    h=np.stack([np.histogram2d(ra[k],z[k],bins=(rb,zb),weights=p[k,j].astype(float))[0] for j in range(4)])
    cl=np.ma.array(h.argmax(0).T,mask=h.sum(0).T==0)
    fig=plt.figure(figsize=(10,8),facecolor='black');ax=fig.add_axes([.07,.15,.86,.66],projection='polar')
    ax.set_theta_zero_location('N');ax.set_thetamin(np.rad2deg(th(110)));ax.set_thetamax(np.rad2deg(th(170)));ax.set_ylim(low,.55);ax.set_rorigin(0)
    ax.grid(False);ax.pcolormesh(th(rb),zb,cl,cmap=ListedColormap(colors),vmin=-.5,vmax=3.5,shading='flat')
    ax.scatter(th(ra[k]),z[k],s=.18,c='white',alpha=.38,lw=0,rasterized=True)
    ticks=np.arange(110,171,10);ax.set_xticks(th(ticks),[f'{r}°' for r in ticks]);ax.set_yticks([x for x in [.1,.2,.3,.4,.5,.55] if x>=low]);ax.grid(color='white',alpha=.26,lw=.55)
    fig.suptitle('DESI BGS  ·  tidal environments in Loa VAC v2',fontsize=22,y=.97)
    fig.text(.5,.895,f'NGC   ·   Dec 21°–24°   ·   {low:.2f} ≤ z < 0.55   ·   λ threshold = 0.20',ha='center')
    fig.text(.5,.855,'Right ascension corrected at Dec 22.5°   ·   radius = observed redshift',ha='center',color='.78')
    fig.legend(handles=[Patch(color=c,label=n) for c,n in zip(colors,['Void','Wall','Filament','Knot'])],loc='lower center',bbox_to_anchor=(.5,.064),ncol=4,frameon=False)
    fig.text(.5,.041,f'{k.sum():,} supported galaxies (white)  ·  tiles: largest mean class probability  ·  empty bins black',ha='center',fontsize=10)
    fig.text(.5,.014,'Projected galaxy environments, not a volume classification or a coherent field draw.',ha='center',color='.7',fontsize=10)
    fig.savefig(out/(tag+'.png'),dpi=160);plt.close(fig)
print(counts)
