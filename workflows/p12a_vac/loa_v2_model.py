"""Blind-tested P12-A v2 deployment and independent full-catalogue acceptance."""
from functools import lru_cache
from pathlib import Path
import sys
import numpy as np
import loa_lowz_pilot as p
from workflows.abacus_tweb.p12a_matched_field_adapter import derive_channels
from lowz_full_inputs import OBS_HASH

CONFIG="46a53300003439e3e9af907d86a19507d8b71b32ca100337d0894e21924829fe"
BLIND="01876dccea8ffa17117adc4714090a829bedd3cc11e912e9ee391914ca8d50e8"
OLD="c21804c7006d6009176ae7ceb9e56350edf0f9537b326cde9c7da5c46f458a96"
cfg=p.read(p.pinned(p.ILL/"configs/p12a_lowz_blind_v2_freeze.json",CONFIG))
folds=sorted(cfg["fold_bindings"])
blind=p.BASE/"p12a_blind_v2_62190393"
def flow():
    net,c=p.reconstruct_fmpe(p.pinned(p.BASE/"p12a_fmpe_sweep_20261128_095646/runs/cos150_s42/raw_e150.pt",cfg["estimator"]),"cuda")
    return net,c,cfg["tau"]

@lru_cache(maxsize=20)
def encoder(fi):
    name=folds[fi];ckh,selh,mh=cfg["fold_bindings"][name]
    m=p.read(p.pinned(p.BASE/"oof_campaign_20261125/summaries"/name/"OOF_SUMMARY_COMPLETE.json",mh))
    binding=p.ROOT/"p12_crossfit_contracts"/("omit_"+name)
    assert m["pass"] and Path(m["contract_root"])==binding and m["terminal_epochs"]==4
    ck=p.pinned(Path(m["checkpoint"]),ckh)
    with p.P10PhaseBalancedLoader(binding) as loader:
        st=p.terminal_export_checkpoint(p.torch_load(ck,"cpu"),p.read(p.pinned(ck.parent/"ARM_A_TRAINING_COMPLETE.json",m["completion_sha256"])),loader,4)
    model=p.unet_impl.UPatch(base=24,latent_channels=32).cuda().eval()
    model.load_state_dict(st.pop("state_dict"))
    return st,model,p.read(p.pinned(binding/"transforms/field/selection_manifest.json",selh))

def channels(v,sel,c):
    raw=dict(counts=v[0],exposure_binary=v[2],basis_0=v[3],basis_1=v[4],basis_2=v[5],radial_bin=v[6])
    ratio=derive_channels(raw,sel["selection"],c,sel["contrast_epsilon"])["log_count_ratio"]
    return np.stack((v[0],v[1],ratio))

def golden(part,fmpe,cal):
    """Replay encoder patches across all 20 folds and one archived draw batch per rank."""
    from types import SimpleNamespace
    ph="ph018";dr=blind/"inputs";pred=blind/"predictions";m=p.read(dr/"FIELDS_READY.json")["phases"][ph]
    with np.load(dr/(ph+".npz")) as f:d=dict(f)
    for fi in range(part,20,16):
        state,model,sel=encoder(fi)
        with np.load(pred/f"enc_{folds[fi]}_{ph}_0.npz") as f:ix=f["idx"];ref=f["pred"]
        subset=d["core"][ix]==d["core"][ix[0]];ii=ix[subset];c=int(d["cap"][ii[0]])
        name=("SGC","NGC")[c];g=m["grids"][name];field=np.load(dr/f"{ph}_{name}_basis.npy",mmap_mode="r")
        a=p.unet_impl.ALIGNMENT_VOXELS
        lo=np.maximum(0,(d["start"][ii[0]]-48)//a*a);hi=np.minimum(g["shape"],(d["stop"][ii[0]]+48+a-1)//a*a)
        raw=channels(field[(slice(None),)+tuple(slice(x,y) for x,y in zip(lo,hi))],sel,c)
        patch=SimpleNamespace(channel_names=p.unet_impl.CHANNELS,values=raw,authoritative_frac_index_local=(d["xyz"][ii]-g["origin_mpc"])/g["cell_mpc"]-.5-lo)
        with p.torch.inference_mode():
            x,pt=p.unet_impl.model_inputs(patch,state["normalization"],"cuda")
            out=model.head(model.sample_latent(x,pt)).cpu().numpy()
        np.testing.assert_allclose(p.increments_to_eigenvalues(p.unscale_increments(out,state["scaler"])),ref[subset],atol=2e-5,rtol=1e-5)
    key=f"{ph}_v2_{part}.npz";seal=p.read(pred/"BOTH_PHASES_FROZEN.json")
    with np.load(p.pinned(pred/key,seal["artifacts"][key])) as f:
        x=(f["context"][:128]-cal["context_mean"])/cal["context_std"];ref=f["raw"][:128]
    p.torch.manual_seed(4788+part)
    np.testing.assert_allclose(p.sample_posterior(fmpe,x.astype("f4"),256,128,"cuda"),ref,rtol=2e-5,atol=2e-5)

def audit(root):
    from lowz_full_vac import save
    ready=root/"inputs/INPUTS_READY.json";digest=p.sha256(ready);rec=p.read(ready)
    report=p.read(p.pinned(blind/"readout/BLIND_RESULT.json",BLIND))
    prev=root.parent/"loa_lowz_62157891"
    old=p.fitsio.read(p.pinned(prev/"DESI_LOA_P12A_LOWZ_V1.fits",OLD),
                      columns=["TARGETID","RA","DEC","Z","CAP","SUPPORTED","QUALITY","DIST_MPC","Q50","Q84","Q16","P_WEB"])
    old=old[np.argsort(old["TARGETID"])];assert (np.diff(old["TARGETID"])>0).all()
    src=p.fitsio.read(p.pinned(p.OBS/"OBSERVED.fits",OBS_HASH),columns=["TARGETID","Z"])
    np.testing.assert_array_equal(np.sort(src["TARGETID"][(src["Z"]>=.01)&(src["Z"]<.55)]),old["TARGETID"])
    for c in rec["caps"]:p.pinned(root/"inputs"/(c["name"]+"_field.npy"),c["field_sha256"])
    dest=root/"DESI_LOA_P12A_LOWZ_V2.fits";tmp=dest.with_suffix(".partial.fits")
    assert not tmp.exists() and not dest.exists()
    Q=["Q05","Q16","Q50","Q84","Q95"]; bins=[.01,.15,.25,.35,.45,.55]
    groups={};seen=np.zeros(len(old),bool);match=[];receipts={};neval=0;okcount=0
    foldmap=np.random.default_rng([20261129,0x4c4f41]).integers(20,size=2**22)
    with p.fitsio.FITS(tmp,"rw") as out:
        for part in range(16):
            dr=root/f"part{part:02}";m=p.read(dr/"COMPLETE.json")
            assert m["part"]==part and m["input_sha256"]==digest
            receipts[str(part)]=p.sha256(dr/"COMPLETE.json");match.extend(m["pilot_ids"])
            for c,name in enumerate(("SGC","NGC")):
                def load(key):
                    f=dr/(name+"_"+key+".npy");return np.load(p.pinned(f,m["artifacts"][f.name]),mmap_mode="r")
                a=load("rows");draw=load("draws");ok=a["SUPPORTED"];n=int(ok.sum());okcount+=n
                assert draw.shape==(n,256,3)
                ix=np.searchsorted(old["TARGETID"],a["TARGETID"])
                assert len(np.unique(ix))==len(ix) and not seen[ix].any();seen[ix]=True
                b=old[ix]
                for key in ("TARGETID","CAP","Z","RA","DEC","QUALITY","SUPPORTED","DIST_MPC"):
                    np.testing.assert_array_equal(a[key],b[key])
                assert (a["CORE_ID"]>=0).all() and np.array_equal(a["FOLD_IDX"],foldmap[a["CORE_ID"]])
                assert np.array_equal(a["DRAW_ROW"][ok],np.arange(n)) and (a["DRAW_ROW"][~ok]==-1).all() and (a["DRAW_PART"]==part).all()
                for k in Q+["P_WEB","BASE"]:assert np.isnan(a[k][~ok]).all() and np.isfinite(a[k][ok]).all()
                q=np.stack([a[k][ok] for k in Q]); assert (np.diff(q,axis=0)>=0).all() and (np.diff(q,axis=-1)>=0).all()
                prob=a["P_WEB"][ok];assert np.allclose(prob.sum(1),1) and ((prob>=0)&(prob<=1)).all()
                ii=np.random.default_rng(600+2*part+c).choice(np.flatnonzero(ok),min(64,n),replace=False)
                ed=draw[a["DRAW_ROW"][ii]];assert np.isfinite(ed).all() and (np.diff(ed,axis=2)>=0).all()
                for k,x in zip(Q,np.quantile(ed,[.05,.16,.5,.84,.95],axis=1)):np.testing.assert_allclose(a[k][ii],x,atol=2e-7,rtol=1e-6)
                cl=(ed>.2).sum(-1);np.testing.assert_array_equal(a["P_WEB"][ii],np.stack([(cl==k).mean(1) for k in range(4)],axis=1));neval+=len(ii)
                for j,(l,h) in enumerate(zip(bins,bins[1:])):
                    sel=ok&(a["Z"]>=l)&(a["Z"]<h)
                    row=groups.setdefault(f"{name}_{j}",np.zeros(11))
                    row+=np.r_[sel.sum(),(a["Q50"][sel]-b["Q50"][sel]).sum(0,dtype=float),
                        ((a["Q84"][sel]-a["Q16"][sel])-(b["Q84"][sel]-b["Q16"][sel])).sum(0,dtype=float),
                        (a["P_WEB"][sel]-b["P_WEB"][sel]).sum(0,dtype=float)]
                if part==0 and c==0:out.write(a,extname="ENV_POSTERIOR",header=dict(MODEL="P12A_V2",PROVIS=True,SBC_PASS=False,NSAMPLE=256,LTHRESH=.2,RSMOOTH=7.,RUNIT="Mpc/h",TAU=cfg["tau"],HIZWARN="z>=0.45: shared eigenvalue offsets possible"))
                else:out[1].append(a)
    assert seen.all() and len(match)==len(set(match))==2210 and okcount==7749237
    # Read the actual FITS back, not just the arrays passed to the writer.
    with p.fitsio.FITS(tmp) as f:
        assert f[1].get_nrows()==len(old)==7813715
        start=0
        for part in range(16):
            for name in ("SGC","NGC"):
                a=np.load(root/f"part{part:02}"/f"{name}_rows.npy",mmap_mode="r")
                b=f[1][start:start+len(a)]
                for key in a.dtype.names:np.testing.assert_array_equal(a[key],b[key])
                start+=len(a)
    assert all(x[0]>0 for x in groups.values())
    tmp.replace(dest)
    save(root/"FULL_VAC_COMPLETE.json",dict(rows=len(old),supported=okcount,catalogue=dest.name,sha256=p.sha256(dest),
        posterior_draws=256,draw_index="part{DRAW_PART:02}/{SGC if CAP=0 else NGC}_draws.npy[DRAW_ROW]",class_order=["void","wall","filament","cluster"],
        quality_bits={"1":"unsupported/no posterior","2":"z>=0.45; ph019 coherent eigenvalue offset about -0.02","32":"provisional; strict SBC failed both blind phases","64":"z>=0.35 selection transfer caution"},
        frozen_config_sha256=CONFIG,folds=folds,loa_domain_key=0x4c4f41,tau=cfg["tau"],fmpe_sha256=cfg["estimator"],blind_result_sha256=BLIND,
        blind_gates={ph:report[ph]["v2"]["gates"] for ph in ("ph018","ph019")},release_calibration_pass=False,
        v1_sha256=OLD,input_sha256=digest,shard_receipts=receipts,pilot_survey_context_rows=len(match),draw_rows_replayed=neval,
        comparison_bins=bins,comparison_columns=["n","delta_median_lambda1","delta_median_lambda2","delta_median_lambda3","delta_width1","delta_width2","delta_width3","delta_p_void","delta_p_wall","delta_p_filament","delta_p_cluster"],
        comparison_v2_minus_v1={k:np.r_[v[0],v[1:]/v[0]].tolist() for k,v in groups.items()}))
if __name__=="__main__":audit(Path(sys.argv[1]))
