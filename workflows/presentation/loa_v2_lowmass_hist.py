"""CIGALE-only observed colour, full-parent v2 left join, no mass completeness cut."""
import hashlib,json,os,sys
from pathlib import Path
import numpy as np,pandas as pd,fitsio
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

def main(d,revision=None):
    preview=os.environ.get('LOA_PLOT_PREVIEW')=='1'
    assert os.environ.get('SLURM_STEP_ID') is not None or (preview and revision is not None)
    rec=json.loads((d/'join/JOIN.json').read_text()); assert rec['posterior_columns_exactly_preserved']
    with fitsio.FITS(rec['joined_path']) as ff:
        rows=np.sort(np.random.default_rng(812).choice(ff[1].get_nrows(),150000,replace=False)) if preview else None
        a=ff[1].read(rows=rows,columns='TARGETID RA DEC Z P_WEB SUPPORTED CIGALE_MATCHED CIGALE_SPECTYPE FLUX_G FLUX_R MASS_CG_15'.split())
    good=a['SUPPORTED']&a['CIGALE_MATCHED']&(np.char.strip(a['CIGALE_SPECTYPE'].astype('U'))=='GALAXY')
    for key in ['MASS_CG_15','FLUX_G','FLUX_R']:good &= np.isfinite(a[key])&(a[key]>0)
    a=a[good];g=-2.5*np.log10(a['FLUX_G']/a['FLUX_R']);m=np.log10(a['MASS_CG_15']);p=a['P_WEB'];z=a['Z'];assert np.allclose(p.sum(1),1)
    bins=np.linspace(-.3,2,93);names=['Void','Wall','Filament','Knot'];colors=['#663399','#00875a','#265db2','#cc6700'];stats={'usable':len(a),'panels':{}}
    def panel(ax,ix,prob,mode,title):
        block={};pp=prob;gr=g[ix];h=pp.argmax(1)
        for j,n in enumerate(names):
            w=(h==j).astype(float) if mode=='modal' else pp[:,j].astype(float)
            cnt=np.histogram(gr,bins,weights=w)[0];tot=w.sum();assert tot>0
            ax.stairs(cnt/(tot*np.diff(bins)),bins,label=n,color=colors[j],lw=1.6)
            block[n]=dict(mean=float(np.average(gr,weights=w)),blue_fraction=float(np.average(gr<.75,weights=w)),outside_display=float(1-cnt.sum()/tot))
        ax.set(title=f'{title} · {mode}\nN = {len(ix):,}',xlabel='Observed g−r [mag]',ylabel='Density per mag')
        stats['panels'][title+' '+mode]=dict(n=len(ix),classes=block)
    if revision is not None:
        revision.mkdir(exist_ok=False)
        low=z<.15;stats['zlow']=int(low.sum());stats['above10']=int((low&(m>=10)).sum())
        def massfig(k,xb,name,title):
            edges=[.01,.15,.25,.35,.45,.55] if name=='full' else [.01,.15]
            lim=pd.read_csv(Path(os.environ['SCRATCH'])/'graphweb_desi/outputs/loa_mass_complete_20261016_v1/mass_limits.csv')
            lim=lim[lim.population=='all']
            fig,ax=plt.subplots(len(edges)-1,4,figsize=(12,2.6*len(edges)),sharex=True,sharey=True,squeeze=False,layout='constrained')
            for i,(lo,hi) in enumerate(zip(edges,edges[1:])):
                s=k&(z>=lo)&(z<hi);yb=np.linspace(-.25,2.25,71)
                lims=lim[(lim.zlo>=lo-1e-6)&(lim.zhi<=hi+1e-6)]
                for j,axis in enumerate(ax[i]):
                    w=p[s,j].astype(float);h=np.histogram2d(m[s],g[s],bins=(xb,yb),weights=w)[0]/w.sum()
                    im=axis.pcolormesh(yb,xb,h,cmap='magma',norm=LogNorm(1e-5,.015))
                    if len(lims) and xb[0]<lims.adopted_logmass95.max()<xb[-1]:axis.axhline(lims.adopted_logmass95.max(),color='cyan',ls='--',lw=1)
                    if i==0:axis.set_title(names[j])
                    if j==0:axis.set_ylabel(f'z={lo:.2f}–{hi:.2f}\nN={s.sum():,}\nlog₁₀(M★/M☉)')
                    if i==len(edges)-2:axis.set_xlabel('Observed g−r [mag]')
            fig.suptitle(title+(' · random sample' if preview else ''));fig.colorbar(im,ax=ax.ravel().tolist(),label='Fraction per class per bin');fig.savefig(revision/(name+'.png'),dpi=155);plt.close(fig)
        massfig(np.ones(len(z),bool),np.linspace(7,12.2,81),'full','Loa v2 · CIGALE · probability weighted · cyan: historical mass limit where available')
        massfig(low&(m<9),np.linspace(min(7.,float(m[low&(m<9)].min())),9.,45),'lowest','Loa v2 · detected galaxies below 10⁹ M☉ · probability weighted')
        fig,ax=plt.subplots(4,2,figsize=(10,12),sharex=True,sharey=True,layout='constrained')
        for row,(lo,hi,title) in enumerate([(-np.inf,8,'log M★ < 8'),(8,9,'8 ≤ log M★ < 9'),(9,9.5,'9 ≤ log M★ < 9.5'),(-np.inf,10,'All below 10¹⁰ M☉')]):
            ix=np.flatnonzero(low&(m>=lo)&(m<hi))
            for col,mode in enumerate(['modal','probability']):panel(ax[row,col],ix,p[ix],mode,title)
        ax[0,0].legend();fig.suptitle('Loa v2 · 0.01 ≤ z < 0.15 · lowest observed masses'+(' · random sample' if preview else ''));fig.savefig(revision/'hist.png',dpi=160)
        (revision/'summary.json').write_text(json.dumps(stats,indent=2));return
    fig,ax=plt.subplots(2,2,figsize=(10,7),sharex=True,sharey=True,layout='constrained')
    for j,(cut,title) in enumerate([(z<.15,'0.01 ≤ z < 0.15 · all masses'),((z<.15)&(m>=9.5)&(m<10),'0.01 ≤ z < 0.15 · 9.5 ≤ log M★ < 10')]):
        ix=np.flatnonzero(cut)
        for k,mode in enumerate(['modal','probability']):panel(ax[j,k],ix,p[ix],mode,title)
    ax[0,0].legend();fig.savefig(d/'lowmass.png',dpi=155);plt.close(fig)
    root=Path(__file__).resolve().parents[2];legacy=root/'DESI_BGS_PRERELEASE_VAC.pkl'
    assert hashlib.sha256(legacy.read_bytes()).hexdigest()=='220a55f95d6bd3ecfb6fdf4da6deb96974feaae94c2e7469e382f92523cb384e'
    old=pd.read_pickle(legacy)
    old=old[~old.TARGETID.duplicated(False)].sort_values('TARGETID')
    ids=old.TARGETID.to_numpy();ii=np.flatnonzero((z<.06)&np.isin(a['TARGETID'],ids));kk=np.searchsorted(ids,a['TARGETID'][ii]);o=old.iloc[kk]
    assert np.array_equal(o.TARGETID,a['TARGETID'][ii])
    sep=3600*np.hypot(((a['RA'][ii]-o.RA.to_numpy()+180)%360-180)*np.cos(np.deg2rad(a['DEC'][ii])),a['DEC'][ii]-o.DEC.to_numpy())
    keep=(sep<1)&(np.abs(z[ii]-o.Z.to_numpy())/(1+z[ii])<.001);ii=ii[keep];o=o.iloc[np.flatnonzero(keep)]
    gp=o[['GAT_'+k+'_PROB' for k in ('VOID','WALL','FILAMENT','CLUSTER')]].to_numpy();assert np.allclose(gp.sum(1),1) and np.array_equal(gp.argmax(1),o.GAT_ENV)
    fig,ax=plt.subplots(2,2,figsize=(10,7),sharex=True,sharey=True,layout='constrained')
    for j,(pp,title) in enumerate([(p[ii],'P12-A v2'),(gp,'Legacy GAT')]):
        for k,mode in enumerate(['modal','probability']):panel(ax[j,k],ii,pp,mode,title)
    fig.suptitle('Same Loa galaxies and CIGALE fluxes · 0.01 ≤ z < 0.06');ax[0,0].legend();fig.savefig(d/'gat_pair.png',dpi=155);plt.close(fig)
    lim=pd.read_csv(Path(os.environ['SCRATCH'])/'graphweb_desi/outputs/loa_mass_complete_20261016_v1/mass_limits.csv')
    lim=lim[lim.population=='all'];fig,axes=plt.subplots(5,4,figsize=(12,13),sharex=True,sharey=True,layout='constrained')
    xb=np.linspace(7,12.2,81);yb=np.linspace(-.25,2.25,71);stats['slice_counts']=[]
    for row,(lo,hi) in enumerate(zip([.01,.15,.25,.35,.45],[.15,.25,.35,.45,.55])):
        k=(z>=lo)&(z<hi);line=lim[(lim.zlo>=lo-1e-6)&(lim.zhi<=hi+1e-6)];stats['slice_counts'].append(int(k.sum()))
        for j,ax in enumerate(axes[row]):
            w=p[k,j].astype(float);hist=np.histogram2d(m[k],g[k],bins=(xb,yb),weights=w)[0]/w.sum()
            im=ax.pcolormesh(xb,yb,hist.T,cmap='magma',norm=LogNorm(1e-5,.015))
            if len(line):ax.axvline(line.adopted_logmass95.max(),color='#36c7e6',ls='--',lw=1.5)
            if row==0:ax.set_title(names[j])
            if j==0:ax.set_ylabel(f'{lo:.2f}–{hi:.2f}\nN={k.sum():,}\ng−r [mag]')
            if row==4:ax.set_xlabel('log₁₀(M★/M☉)')
    fig.suptitle('Loa v2 · all detected masses · dashed: highest historical 95% mass limit in slice where available')
    fig.colorbar(im,ax=axes.ravel().tolist(),label='Fraction per environment per bin');fig.savefig(d/'mass_slices.png',dpi=155)
    (d/'plots.json').write_text(json.dumps(stats,indent=2))
if __name__=='__main__':main(*map(Path,sys.argv[1:]))
