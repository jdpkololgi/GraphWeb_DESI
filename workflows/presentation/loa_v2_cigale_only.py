"""Revisit two disjoint historical Loa selections. Only Zou catalogue properties."""
import os,sys,json
from pathlib import Path
import numpy as np, fitsio
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

def run(out):
    assert os.environ.get('SLURM_STEP_ID') is not None
    base=Path(os.environ['SCRATCH'])/'graphweb_desi'
    v=fitsio.read(str(base/'catalogs/loa_v2_recovery_62254230/DESI_LOA_P12A_LOWZ_V2.fits'),columns=['TARGETID','SUPPORTED','P_WEB','Z'])
    v=v[np.argsort(v['TARGETID'])];assert (np.diff(v['TARGETID'])>0).all()
    source='/global/cfs/cdirs/desicollab/users/zouhu/vac/dr2/dr2_galaxy_sedfitting_v1.0.fits'
    names=['Void','Wall','Filament','Knot'];result={}
    fig,ax=plt.subplots(2,2,figsize=(10,7),layout='constrained')
    for wi,(tag,label,floor) in enumerate([('z015020','0.15–0.20',10.60),('z020030','0.20–0.30',10.96)]):
        path=base/f'outputs/loa_rest_colour_20261016_v1/observed_original_{tag}.fits'
        a=fitsio.read(str(path),columns=['TARGETID','CIGALE_SOURCE_ROW','Z'])
        a=a[np.argsort(a['CIGALE_SOURCE_ROW'])];assert (np.diff(a['CIGALE_SOURCE_ROW'])>0).all()
        s=fitsio.read(source,rows=a['CIGALE_SOURCE_ROW'],columns=['TARGETID','MASS_CG_15','SFR_CG_15','FLUX_G','FLUX_R'])
        np.testing.assert_array_equal(a['TARGETID'],s['TARGETID']);assert len(np.unique(a['TARGETID']))==len(a)
        i=np.searchsorted(v['TARGETID'],a['TARGETID']);has=i<len(v);i=i.clip(max=len(v)-1)
        has &= v['TARGETID'][i]==a['TARGETID']
        np.testing.assert_allclose(v['Z'][i[has]],a['Z'][has],rtol=0,atol=1e-5)
        valid=has&v['SUPPORTED'][i]&(s['FLUX_G']>0)&(s['FLUX_R']>0)&(s['SFR_CG_15']>=0)
        for col in ['MASS_CG_15','SFR_CG_15','FLUX_G','FLUX_R']:valid &= np.isfinite(s[col])
        z=a['Z'][valid];p=v['P_WEB'][i[valid]].astype(float);s=s[valid]
        np.testing.assert_allclose(p.sum(1),1);m=np.log10(s['MASS_CG_15'].astype(float))
        assert m.min()>=floor-1e-5
        gr=-2.5*np.log10(s['FLUX_G'].astype(float)/s['FLUX_R']);q=s['SFR_CG_15']/s['MASS_CG_15']<1e-11
        h=np.eye(4)[p.argmax(1)];_,cell=np.unique(np.stack([np.floor((m-6)/.1),np.floor((z.astype(float)-.01)/.01)],axis=1),axis=0,return_inverse=True)
        def totals(w):return np.stack([np.bincount(cell,weights=x) for x in w.T],axis=1)
        H,S,S2=totals(h),totals(p),totals(p*p)
        good=((H>=20)&(S*S>=20*np.maximum(S2,1e-20))).all(1);target=np.bincount(cell)*good
        assert target.sum()>0
        res=result[tag]=dict(parent=len(a),joined=int(has.sum()),used=len(p),common=int(target.sum()),methods={})
        for method,weight,counts in [('modal',h,H),('probability',p,S)]:
            ww=weight*(target[:,None]/np.maximum(counts,1e-20))[cell]
            np.testing.assert_allclose(totals(ww),np.broadcast_to(target[:,None],counts.shape),atol=1e-6)
            mu=np.average(np.tile(gr[:,None],(1,4)),weights=ww,axis=0)
            fq=(q@ww)/ww.sum(0)
            res['methods'][method]=dict(gr=mu.tolist(),quenched_fraction=fq.tolist())
            for axis,y in zip(ax[wi],[mu,fq]):
                axis.plot(names,y,'o-' if method=='modal' else 's--',label=method)
        for axis,yl in zip(ax[wi],['Mean observed g−r [mag]','Quenched fraction']):
            axis.set(title=f'z = {label} · log M★ ≥ {floor:.2f}',ylabel=yl);axis.grid(axis='y',alpha=.2)
        if wi==0:
            ax[0,0].legend();x=np.linspace(10.6,11.95,75);y=np.linspace(.0,2.,85)
            ff,aa=plt.subplots(1,4,figsize=(13,3.8),sharex=True,sharey=True,layout='constrained')
            for j,axis in enumerate(aa):
                hist=np.histogram2d(m,gr,bins=(x,y),weights=p[:,j])[0]/p[:,j].sum()
                im=axis.pcolormesh(x,y,hist.T,norm=LogNorm(1e-5,.008),cmap='magma');axis.set(title=names[j],xlabel='log₁₀(M★/M☉)')
            aa[0].set_ylabel('Observed g−r [mag]');ff.colorbar(im,ax=aa,label='Fraction of environment per bin')
            ff.suptitle('Loa v2 · probability-weighted CIGALE catalogue · 0.15 ≤ z < 0.20')
            ff.savefig(out/'colour_mass.png',dpi=165)
    fig.suptitle('Loa v2 · CIGALE-only properties on a common mass–redshift distribution')
    fig.savefig(out/'matched_properties.png',dpi=165);(out/'properties.json').write_text(json.dumps(result,indent=2))

if __name__=='__main__':run(Path(sys.argv[1]))
