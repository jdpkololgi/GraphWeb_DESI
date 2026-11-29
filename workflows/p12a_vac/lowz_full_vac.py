"""Corrected P12-A full-footprint catalogue; per-galaxy joint draws, not field draws."""
import os
import sys
import json
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import loa_lowz_pilot as p
from lowz_full_inputs import OBS_HASH

ENC="434391eecb733d082cb7add4ce806fec1ead41e682d55c7d461c64207831736d"
CAL="f886513f79c8c8e55c74792faba669682c409ce9aa850d2fa5110293c73fc34a"
dtype=[("TARGETID","i8"),("RA","f8"),("DEC","f8"),("Z","f8"),("CAP","i1"),
       ("SUPPORTED","?"),("QUALITY","i2"),("DIST_MPC","f4"),("BASE","f4",(3,)),
       ("Q05","f4",(3,)),("Q16","f4",(3,)),("Q50","f4",(3,)),("Q84","f4",(3,)),("Q95","f4",(3,)),
       ("P_WEB","f4",(4,)),("DRAW_PART","i2"),("DRAW_ROW","i4")]
def save(path,d):
    t=path.with_suffix(".tmp");t.write_text(json.dumps(d,indent=2));t.replace(path)

def baseline():
    m=p.read(p.BASE/"p12a_lowz_development_summaries_61930825/ph012/OOF_SUMMARY_COMPLETE.json")
    ck=p.pinned(Path(m["checkpoint"]),ENC)
    with p.P10PhaseBalancedLoader(p.FULL) as l:
        state=p.terminal_export_checkpoint(p.torch_load(ck,"cpu"),p.read(ck.parent/"ARM_A_TRAINING_COMPLETE.json"),l,4)
    model=p.unet_impl.UPatch(base=24,latent_channels=32).cuda().eval()
    model.load_state_dict(state["state_dict"])
    fmpe,cal=p.reconstruct_fmpe(p.pinned(p.FIT/"seed_42/fmpe_estimator.pt",p.KEYS[42]),"cuda")
    tau=p.read(p.pinned(p.ILL/"docs/evidence/p12/development_20261128/seed42.json",CAL))["tau"]
    return state,model,fmpe,cal,tau

def worker(root,part,v2=False,smoke=False):
    if smoke and not v2:raise ValueError("two-core gate requires v2")
    finished_cores=[]
    ready=root/"inputs/INPUTS_READY.json"; rec=p.read(ready)
    assert 0<=part<16 and rec["rows"]==7813715
    out=root/f"part{part:02}";out.mkdir(exist_ok=False)
    torch=p.torch
    torch.backends.cudnn.benchmark=False
    torch.backends.cudnn.allow_tf32=torch.backends.cuda.matmul.allow_tf32=False
    torch.use_deterministic_algorithms(True)
    if v2:
        import loa_v2_model as deployment
        fmpe,cal,tau=deployment.flow()
        torch.backends.cudnn.deterministic=True
        deployment.golden(part,fmpe,cal)
    else:state,model,fmpe,cal,tau=baseline()
    pilot=p.BASE/"loa_lowz_pilot_ed373de"
    refs={}
    for r in p.read(pilot/"INTERNAL_PILOT_COMPLETE.json"):
        with np.load(pilot/('{cap}_{shell}_{region}.npz'.format(**r))) as f:
            refs.update(zip(f["targetid"],zip(f["support"],f["context"])))
    matched=[]; ns=0
    for c,cap in enumerate(rec["caps"]):
        name=cap["name"]; dr=root/"inputs"
        with np.load(p.pinned(dr/f"{name}_rows.npz",cap["rows_sha256"])) as z:d=dict(z)
        # Contiguous groups, split by row count rather than equal galaxy counts per core.
        bounds=np.searchsorted(d["starts"],np.linspace(0,len(d["ids"]),17))
        first,last=bounds[part:part+2]
        breaks=np.r_[d["starts"],len(d["ids"])]
        if smoke:
            supported=np.flatnonzero(np.add.reduceat(d["support"].astype("i8"),d["starts"])[first:last]>0)
            if len(supported)<2:raise RuntimeError("Need two supported cores for regression gate")
            last=first+supported[1]+1
        left,right=breaks[[first,last]]
        a=np.zeros(right-left,dtype=dtype+([("CORE_ID","i4"),("FOLD_IDX","i1")] if v2 else []))
        for key,src in [("TARGETID","ids"),("RA","ra"),("DEC","dec"),("Z","z"),("SUPPORTED","support"),("DIST_MPC","distance")]:
            a[key]=d[src][left:right]
        a["CAP"]=c;a["DRAW_PART"]=part;a["DRAW_ROW"]=-1
        a["QUALITY"]=32+1*(~a["SUPPORTED"])+2*(a["Z"]>=.45)+64*(a["Z"]>=.35)
        for key in ("BASE","Q05","Q16","Q50","Q84","Q95","P_WEB"):a[key]=np.nan
        n=int(a["SUPPORTED"].sum()); drawsfile=out/f"{name}_draws.npy"
        draws=np.lib.format.open_memmap(drawsfile,mode="w+",dtype="f4",shape=(n,256,3));offset=0
        field=np.load(dr/f"{name}_field.npy",mmap_mode="r");shape=np.array(field.shape[1:]);align=p.unet_impl.ALIGNMENT_VOXELS
        for k in range(first,last):
            i,j=breaks[k:k+2];sl=slice(i-left,j-left);ok=a["SUPPORTED"][sl]
            if v2:
                fi=int(d["fold"][k]);state,model,sel=deployment.encoder(fi)
                start=d["lo"][k];stop=d["hi"][k]
                a["CORE_ID"][sl]=d["core_id"][k];a["FOLD_IDX"][sl]=fi
            else:
                start=20*d["core"][k];stop=np.minimum(shape,start+20)
            lo=np.maximum(0,(start-48)//align*align);hi=np.minimum(shape,(stop+48+align-1)//align*align)
            raw=field[(slice(None),)+tuple(slice(x,y) for x,y in zip(lo,hi))]
            if v2:raw=deployment.channels(raw,sel,c)
            patch=SimpleNamespace(channel_names=p.unet_impl.CHANNELS,values=raw,authoritative_frac_index_local=d["frac"][i:j]-lo)
            with torch.inference_mode():
                x,pt=p.unet_impl.model_inputs(patch,state["normalization"],"cuda")
                pred=p.increments_to_eigenvalues(p.unscale_increments(model.head(model.sample_latent(x,pt)).cpu().numpy(),state["scaler"])).astype("f4")
            ctx=np.column_stack((pred,d["z"][i:j],np.log(np.maximum(d["density"][i:j].astype("f4"),1e-12)),
                                np.full(j-i,c),np.log1p(d["distance"][i:j]))).astype("f4")
            for ix,tid in enumerate(d["ids"][i:j]):
                if tid in refs:
                    support,reference=refs[tid]; assert support==ok[ix]
                    which=slice(3,None) if v2 else slice(None)
                    np.testing.assert_allclose(ctx[ix,which],reference[which],rtol=1e-5,atol=2e-5);matched.append(int(tid))
            if not ok.any():continue
            inds=np.flatnonzero(ok)+i-left;a["BASE"][inds]=pred[ok]
            x=(ctx[ok]-cal["context_mean"])/cal["context_std"]
            torch.manual_seed(42110000+1000000*c+int(k))
            for h in range(0,len(inds),128):
                ix=inds[h:h+128]
                s=p.sample_posterior(fmpe,x[h:h+128].astype("f4"),256,128,"cuda");mean=s.mean(1,keepdims=True)
                e=p.theta_to_eigenvalues((mean+tau*(s-mean))*cal["theta_std"]+cal["theta_mean"]).astype("f4")
                assert np.isfinite(e).all() and (np.diff(e,axis=2)>=0).all()
                for key,quantile in zip(("Q05","Q16","Q50","Q84","Q95"),np.quantile(e,[.05,.16,.5,.84,.95],axis=1)):a[key][ix]=quantile
                cl=(e>.2).sum(2);a["P_WEB"][ix]=np.stack([(cl==n).mean(1) for n in range(4)],axis=1)
                draws[offset:offset+len(ix)]=e;a["DRAW_ROW"][ix]=np.arange(offset,offset+len(ix));offset+=len(ix)
        assert offset==n;ns+=n;draws.flush();del draws
        if smoke:
            finished_cores=np.unique(a["CORE_ID"][a["SUPPORTED"]]).tolist()
            assert len(finished_cores)==2 and n and np.isfinite(a["Q50"][a["SUPPORTED"]]).all()
            save(out/"TWO_CORES_PASS.json",dict(cores=finished_cores,supported=n));return
        np.save(out/f"{name}_rows.npy",a)
    save(out/"COMPLETE.json",dict(part=part,supported=ns,pilot_ids=matched,input_sha256=p.sha256(ready),
         artifacts={f.name:p.sha256(f) for f in out.glob("*.npy")}))

def merge(root):
    ready=root/"inputs/INPUTS_READY.json"; digest=p.sha256(ready); rec=p.read(ready)
    # Verify the cached observer fields before accepting any merged result.
    for cap in rec["caps"]:p.pinned(root/"inputs"/(cap["name"]+"_field.npy"),cap["field_sha256"])
    ids=[];matched=[];total=0
    dest=root/"DESI_LOA_P12A_LOWZ_V1.fits";tmp=dest.with_suffix(".partial.fits")
    if dest.exists() or tmp.exists():raise FileExistsError(dest)
    with p.fitsio.FITS(tmp,"rw") as f:
        for part in range(16):
            out=root/f"part{part:02}";m=p.read(out/"COMPLETE.json");assert m["part"]==part and m["input_sha256"]==digest
            matched+=m["pilot_ids"]
            for name in ("SGC","NGC"):
                for suffix in ("rows","draws"):
                    key=f"{name}_{suffix}.npy";p.pinned(out/key,m["artifacts"][key])
                a=np.load(out/f"{name}_rows.npy");ok=a["SUPPORTED"];total+=int(ok.sum())
                assert np.allclose(a["P_WEB"][ok].sum(1),1) and np.isnan(a["P_WEB"][~ok]).all()
                assert np.array_equal(a["DRAW_ROW"][ok],np.arange(ok.sum())) and (a["DRAW_ROW"][~ok]==-1).all()
                if not ids:f.write(a,extname="ENV_POSTERIOR",header=dict(MODEL="P12A_LOWZ",NSAMPLE=256,LTHRESH=.2,RSMOOTH=7.,RUNIT="Mpc/h",SBC_PASS=False,PROVIS=True))
                else:f[1].append(a)
                ids.append(a["TARGETID"])
    assert len(matched)==len(set(matched))==2210
    src=p.fitsio.read(p.pinned(p.OBS/"OBSERVED.fits",OBS_HASH),columns=["TARGETID","Z"])
    expected=np.sort(src["TARGETID"][(src["Z"]>=.01)&(src["Z"]<.55)])
    actual=p.fitsio.read(tmp,columns=["TARGETID"])["TARGETID"]
    assert np.array_equal(actual,np.concatenate(ids)) and np.array_equal(np.sort(actual),expected) and (np.diff(expected)>0).all()
    assert total==sum(c["supported"] for c in rec["caps"])
    tmp.replace(dest)
    save(root/"FULL_VAC_COMPLETE.json",dict(rows=len(actual),supported=total,pilot_rows_replayed=len(matched),
         catalogue=dest.name,sha256=p.sha256(dest),encoder=ENC,fmpe=p.KEYS[42],calibration=CAL,input_sha256=digest,
         class_order=["void","wall","filament","cluster"],draw_index="part{DRAW_PART:02}/{SGC if CAP=0 else NGC}_draws.npy[DRAW_ROW]; supported rows only",
         quality_bits={"1":"unsupported; null posterior","2":"z>=0.45","32":"development SBC failed; blind untested","64":"high-z selection transfer caution"},
         note="Per-galaxy joint draws; not coherent field realizations. ph006 width scale, ph012/013 SBC failed; blind phases unopened."))

if __name__=="__main__":
    if not __debug__ or not os.getenv("SLURM_JOB_ID"):raise RuntimeError("allocation required")
    if sys.argv[1] in ("worker","worker-v2","smoke-v2"):worker(Path(sys.argv[2]),int(sys.argv[3]),sys.argv[1]!="worker",sys.argv[1]=="smoke-v2")
    elif sys.argv[1]=="merge":merge(Path(sys.argv[2]))
    else:raise ValueError(sys.argv[1])
