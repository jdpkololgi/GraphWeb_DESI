"""Package existing Loa draws without changing the inference."""
from pathlib import Path
import hashlib
import json
import os
import shutil
from concurrent.futures import ThreadPoolExecutor

import fitsio
import h5py
import numpy as np

def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()

def summarize(e):
    return np.quantile(e,[.05,.16,.50,.84,.95],axis=1),(e>.2).sum(-1)

def build(src, dest):
    meta=json.loads((src/'FULL_VAC_COMPLETE.json').read_text())
    original=src/meta['catalogue']
    assert not dest.exists() and digest(original)==meta['sha256']
    tmp=dest.with_name(dest.name+'.building')
    tmp.mkdir(mode=0o700)
    summary=tmp/'LOA_TWEB.fits'
    posterior=tmp/'LOA_TWEB_POSTERIORS.h5'
    names=['TARGETID','RA','DEC','Z','CAP','SUPPORTED','QUALITY','DIST_MPC']
    probs=['P_VOID','P_WALL','P_FILAMENT','P_CLUSTER']
    quant=[5,16,50,84,95]
    n=meta['supported']
    arrays={(i,j):np.load(src/f'part{i:02d}'/f'{cap}_draws.npy',mmap_mode='r')
            for i in range(16) for j,cap in enumerate(['SGC','NGC'])}
    seen={k:np.zeros(len(a),bool) for k,a in arrays.items()}
    assert sum(map(len,seen.values()))==n
    with ThreadPoolExecutor(48) as pool, fitsio.FITS(str(original)) as source, fitsio.FITS(str(summary),'rw') as out, h5py.File(posterior,'x') as h:
        assert source[1].get_nrows()==meta['rows']
        ids=h.create_dataset('TARGETID',(n,),dtype='i8')
        draws=h.create_dataset('EIGENVALUE_SAMPLES',(n,256,3),dtype='f4',chunks=(256,256,3),fletcher32=True)
        h.attrs['axes']='galaxy, joint draw, ordered eigenvalue (lambda1, lambda2, lambda3)'
        h.attrs['source_sha256']=meta['sha256']
        offset=0
        for start in range(0,meta['rows'],16384):
            a=source[1][start:min(start+16384,meta['rows'])]
            ok=a['SUPPORTED'].astype(bool)
            np.testing.assert_array_equal(ok,(a['QUALITY']&1)==0)
            fields=[(k,a.dtype[k].newbyteorder('=')) for k in names]
            fields += [(f'LAMBDA{i}_P{q:02d}','f4') for i in (1,2,3) for q in quant]
            b=np.empty(len(a),fields+[(k,'f4') for k in probs]+[('WEB_CLASS','i2'),('WEB_CONFIDENCE','f4'),('POST_ROW','i8')])
            for k in names:b[k]=a[k]
            e=np.empty((ok.sum(),256,3),'f4')
            t=a[ok]
            for k,v in arrays.items():
                mask=(t['DRAW_PART']==k[0])&(t['CAP']==k[1])
                r=t['DRAW_ROW'][mask]
                assert (r>=0).all() and not seen[k][r].any()
                seen[k][r]=True
                e[mask]=v[r]
            assert np.isfinite(e).all() and (np.diff(e,axis=2)>=0).all()
            pieces=list(pool.map(summarize,np.array_split(e,48)))
            for q,x in zip(quant,np.concatenate([v[0] for v in pieces],axis=1)):
                np.testing.assert_allclose(x,t[f'Q{q:02d}'],atol=2e-7,rtol=1e-6)
                for j in range(3):b[f'LAMBDA{j+1}_P{q:02d}']=a[f'Q{q:02d}'][:,j]
            cl=np.concatenate([v[1] for v in pieces])
            for i,k in enumerate(probs):
                b[k]=a['P_WEB'][:,i]
                np.testing.assert_array_equal(b[k][ok],(cl==i).mean(1))
            b['WEB_CLASS']=np.where(ok,a['P_WEB'].argmax(1),-1)
            b['WEB_CONFIDENCE']=a['P_WEB'].max(1)
            stop=offset+len(t)
            b['POST_ROW']=-1
            b['POST_ROW'][ok]=np.arange(offset,stop)
            ids[offset:stop]=t['TARGETID']
            draws[offset:stop]=e
            if start==0:out.write(b,extname='TWEB',header={'LTHRESH':0.2,'NDRAWS':256,'VACVER':'v2-provisional'})
            else:out[1].append(b)
            offset=stop
            if start%524288==0:print('verified and written',offset,flush=True)
        assert offset==n and all(v.all() for v in seen.values())
    print('full readback',flush=True)
    with fitsio.FITS(str(summary)) as out,h5py.File(posterior,'r') as h:
        assert out[1].get_nrows()==meta['rows']
        assert len(np.unique(h['TARGETID'][:]))==n
        for start in range(0,meta['rows'],32768):
            b=out[1][start:min(start+32768,meta['rows'])]
            t=b[b['SUPPORTED'].astype(bool)]
            if len(t):
                sl=slice(t['POST_ROW'][0],t['POST_ROW'][-1]+1)
                np.testing.assert_array_equal(h['TARGETID'][sl],t['TARGETID'])
                assert np.isfinite(h['EIGENVALUE_SAMPLES'][sl]).all()
    print('checksumming',flush=True)
    shutil.copyfile(Path(__file__).with_name('loa_user_guide.md'),tmp/'README.md')
    (tmp/'manifest.json').write_text(json.dumps({k:meta[k] for k in
        ('rows','supported','posterior_draws','quality_bits','class_order','tau','frozen_config_sha256','fmpe_sha256','blind_gates','release_calibration_pass')} |
        {'source_fits_sha256':meta['sha256']},indent=2))
    (tmp/'SHA256SUMS').write_text(''.join(f'{digest(p)}  {p.name}\n' for p in sorted(tmp.iterdir())))
    for p in tmp.iterdir():p.chmod(0o644)
    tmp.chmod(0o755)
    tmp.rename(dest)

if __name__=='__main__':
    assert os.environ.get('SLURM_JOB_ID') and not os.environ.get('SLURM_JOB_GPUS')
    root=Path(os.environ['SCRATCH'])
    build(root/'graphweb_desi/catalogs/loa_v2_recovery_62254230',root/'Loa_TWeb_VAC_v2')
