"""Parity-gated internal pilot, corrected P12-A. Never a release writer."""
import json
import os
import socket
import sys
from pathlib import Path
from types import SimpleNamespace

import fitsio
import numpy as np
import torch
from astropy.cosmology import Planck18

ILL = Path(os.environ.get("ILLUSTRIS_ROOT", "/global/u2/d/dkololgi/TNG/Illustris"))
sys.path.insert(0, str(ILL))
from workflows.abacus_tweb import p3a_build_canonical_fields as grid
from workflows.abacus_tweb import p3br_build_random_response as random
from workflows.abacus_tweb.p10_build_phase_index import cartesian_points
from workflows.abacus_tweb.p12a_matched_field_adapter import MatchedFieldPatchAdapter, derive_channels
from workflows.sbi.build_cfm_matched_response import source_point_mask
from workflows.sbi.p12a_cic_response_basis import project_basis
from workflows.sbi.p12a_parent_response import sample_centres
from workflows.sbi.p12_export_unet_summaries import (
    P10PhaseBalancedLoader, terminal_export_checkpoint, torch_load, unet_impl,
    sha256, increments_to_eigenvalues, unscale_increments, ntilde_at_rows)
from workflows.sbi.lowz_fmpe_development import BASE, DEV, DIGEST, FIT, KEYS
from workflows.sbi.p12a_blind_inference import reconstruct_fmpe
from workflows.sbi.p12_train_base_response_fmpe import sample_posterior, theta_to_eigenvalues

ROOT = BASE / "p12a_lowz_20261029_v1"
FULL = ROOT / "training_contract_v1"
OBS = BASE / "e2e_field_v3/lowz_loa_preparation_61911547"
RADIAL = dict(context_redshift=[0., .6], excluded_sentinel_redshift=[.585, .595])
SHELL = np.array([.01, .15, .25, .35, .45, .55])
read = lambda p: json.loads(Path(p).read_text())


def pinned(path, digest):
    if sha256(path) != digest:
        raise ValueError("Changed artifact: " + str(path))
    return path


def channels(rows, pts, angular, cap, spec, start, stop, selection, schema):
    name = ("SGC", "NGC")[cap]
    cell = spec.cell_mpc
    origin = np.asarray(spec.origin) + cell * start
    shape = stop - start
    # Include the CIC stencil outside the patch; preserve source row order.
    nearby = np.all((pts[:, :3] >= origin-cell) &
                    (pts[:, :3] <= origin+cell*(shape+1)), axis=1)
    good, _ = source_point_mask(rows[nearby], angular, name, RADIAL)
    local = grid.GridSpec(tuple(origin), tuple(shape), cell, 0.)
    counts, _ = grid.cic_deposit(pts[nearby, :3][good], local)
    mask = angular["support"].astype(bool) & (angular["domain"]//2 == cap)
    z, r = grid.cosmology_lookup()
    raw = grid.field_block(local, tuple(slice(0,n) for n in shape), counts, mask,
                           256, z, r, None, schema)
    s = selection["selection"]
    radii = Planck18.comoving_distance(s["bin_edges"]).value
    ratio = np.empty(tuple(shape), "f4")
    for sl in grid.iter_chunks(shape, (24,24,24)):
        off = np.array([i.start for i in sl])
        size = np.array([i.stop-i.start for i in sl])
        w,b = project_basis(origin+cell*off, size, cell, angular, cap, radii, s["valid"][cap])
        block = dict(radial_bin=b, counts=counts[sl], exposure_binary=raw["exposure_binary"][sl])
        block.update({f"basis_{j}": v.astype("f4") for j,v in enumerate(w)})
        ratio[sl] = derive_channels(block,s,cap,selection["contrast_epsilon"])["log_count_ratio"]
    return np.stack((counts, raw["exposure_apodized"], ratio))


def run(out):
    if not __debug__ or not socket.gethostname().startswith("nid") or not os.getenv("SLURM_JOB_ID"):
        raise RuntimeError("Allocation required")
    out.mkdir(exist_ok=False, parents=True)
    torch.backends.cuda.matmul.allow_tf32 = torch.backends.cudnn.allow_tf32 = False
    torch.backends.cudnn.benchmark = False
    torch.use_deterministic_algorithms(True)
    ph = "ph012"
    p = ROOT/ph
    receipt = read(BASE/"p12a_lowz_development_summaries_61930825"/ph/"OOF_SUMMARY_COMPLETE.json")
    ck = pinned(Path(receipt["checkpoint"]), "434391eecb733d082cb7add4ce806fec1ead41e682d55c7d461c64207831736d")
    with P10PhaseBalancedLoader(FULL) as loader:
        state = terminal_export_checkpoint(torch_load(ck,"cpu"),read(ck.parent/"ARM_A_TRAINING_COMPLETE.json"),loader,4)
    model = unet_impl.UPatch(base=24, latent_channels=32).cuda().eval()
    model.load_state_dict(state["state_dict"])
    fmpe, calibration = reconstruct_fmpe(pinned(FIT/"seed_42/fmpe_estimator.pt",KEYS[42]),"cuda")
    tau = read(pinned(ILL/"docs/evidence/p12/development_20261128/seed42.json",
                 "f886513f79c8c8e55c74792faba669682c409ce9aa850d2fa5110293c73fc34a"))["tau"]
    selpath = pinned(FULL/"transforms/field/selection_manifest.json",
                     "8fe4b4851a2616cc6678a19206ac11d64368fca98c70680929c0dc2b54ff5109")
    selection = read(selpath)
    schema = read(ROOT/"p3_base.json")
    geometry = read(p/"p12a_lowz_geometry_response/GEOMETRY.json")
    parent = read(p/"p1_canonical/manifest.json")
    fields = read(p/"p3_fields/field_manifest.json")
    with np.load(pinned(DEV,DIGEST)) as f:
        context, ids, phase = (f[k] for k in ("context","parent_node_id","phase_index"))
    # Raw posterior draws must replay the archived first complete 128-row batch.
    with np.load(BASE/"p12a_dev_6ade76a/42/rank0.npz") as ref:
        idx = ref["idx"][:128]
        assert (phase[idx]==20).all()
        x = (context[idx]-calibration["context_mean"])/calibration["context_std"]
        torch.manual_seed(4788)
        draws = sample_posterior(fmpe,x.astype("f4"),256,128,"cuda")
        np.testing.assert_allclose(draws,ref["samples"][:128],rtol=2e-5,atol=2e-5)
    print("archived posterior replay passed", flush=True)
    def evaluate(rows,pts,angular,cap,spec,start,stop,ii):
        raw = channels(rows,pts,angular,cap,spec,start,stop,selection,schema)
        frac = (pts[ii,:3]-spec.origin)/spec.cell_mpc-.5
        patch = SimpleNamespace(channel_names=unet_impl.CHANNELS,values=raw,
                                authoritative_frac_index_local=frac-start)
        with torch.inference_mode():
            x,coord = unet_impl.model_inputs(patch,state["normalization"],"cuda")
            y = model.head(model.sample_latent(x,coord)).cpu().numpy()
        pred = increments_to_eigenvalues(unscale_increments(y,state["scaler"])).astype("f4")
        mask = angular["support"].astype(bool)&(angular["domain"]//2==cap)
        dist,sup = sample_centres(pts[ii],dict(grid=spec.as_dict()),mask,
                                  random.angular_boundary_distance(mask),geometry)
        z=rows["Z"][ii]
        caps=np.full(len(ii),cap,dtype="i1")
        density=ntilde_at_rows(selection,caps,z).astype("f4")
        ctx=np.column_stack((pred,z,np.log(np.maximum(density,1e-12)),caps,np.log1p(dist))).astype("f4")
        return raw,ctx,sup
    rows=fitsio.read(parent["parent"],columns=["RA","DEC","Z"])
    pts=cartesian_points(rows["RA"],rows["DEC"],rows["Z"])
    with np.load(fields["angular_support"]["source"]) as f: angular=dict(f)
    adapter=MatchedFieldPatchAdapter(FULL/"adapters"/ph/"field",selection_manifest=selpath)
    with np.load(read(FULL/"phases"/ph/"phase_contract.json")["inputs"]["assignment"]) as f:
        lookup=np.full(len(pts),-1,"i8");lookup[f["parent_node_id"]]=f["core_id"]
    golden=[]
    for cap in (0,1):
        candidates=np.flatnonzero((phase==21)&(context[:,5]==cap)&(context[:,3]<.15))
        core=lookup[ids[candidates[0]]]
        ii=candidates[lookup[ids[candidates]]==core][:128]
        ref=adapter.extract(int(core),48,unet_impl.CHANNELS,alignment_voxels=unet_impl.ALIGNMENT_VOXELS)
        spec=random.grid_from_component(fields["components"][("SGC","NGC")[cap]])
        raw,ctx,sup=evaluate(rows,pts,angular,cap,spec,ref.context_start,ref.context_stop,ids[ii])
        np.testing.assert_allclose(raw,ref.values,rtol=1e-5,atol=2e-5)
        np.testing.assert_allclose(ctx,context[ii],rtol=1e-5,atol=2e-5)
        assert sup.all()
        golden.append(dict(cap=cap,core=int(core),rows=len(ii),max_context_delta=float(abs(ctx-context[ii]).max())))
    (out/"GOLDEN_PASS.json").write_text(json.dumps(golden,indent=2))
    del rows,pts,angular
    rows=fitsio.read(pinned(OBS/"OBSERVED.fits","ed69cbc5412bce4323a1e4bd6fa91876be1d7c325b79780f7acde43559c13ec7"))
    with np.load(pinned(OBS/"ANGULAR.npz","78b9a0691765abc9b8e5b4eee1b327173342f7fa42b24ed6522d73fdee1cf67e")) as f: angular=dict(f)
    pts=cartesian_points(rows["RA"],rows["DEC"],rows["Z"])
    rng=np.random.default_rng(20261128)
    report=[]
    for cap in (0,1):
        spec=grid.grid_from_xyz(pts[pts[:,3]==cap,:3],5.,40.)
        mask=angular["support"].astype(bool)&(angular["domain"]//2==cap)
        angle=random.angular_boundary_distance(mask)
        for shell,(lo,hi) in enumerate(zip(SHELL[:-1],SHELL[1:])):
            candidates=np.flatnonzero((pts[:,3]==cap)&(rows["Z"]>=lo)&(rows["Z"]<hi))
            ii=rng.choice(candidates,min(4096,len(candidates)),replace=False)
            dist,sup=sample_centres(pts[ii],dict(grid=spec.as_dict()),mask,angle,geometry)
            eligible=ii[sup]; ds=dist[sup]
            for edge,j in [("edge",np.argmin(ds)),("interior",np.argmax(ds))]:
                origin=np.asarray(spec.origin)
                start=(np.floor((pts[eligible[j],:3]-origin)/5).astype(int)//20)*20
                stop=np.minimum(start+20,spec.shape)
                local=np.floor((pts[candidates,:3]-origin)/5)
                take=candidates[np.all((local>=start)&(local<stop),axis=1)]
                take=rng.choice(take,min(128,len(take)),replace=False)
                a=unet_impl.ALIGNMENT_VOXELS
                _,ctx,ok=evaluate(rows,pts,angular,cap,spec,np.maximum(0,(start-48)//a*a),
                        np.minimum(spec.shape,(stop+48+a-1)//a*a),take)
                if not ok.any(): raise ValueError("No supported pilot rows")
                x=(ctx[ok]-calibration["context_mean"])/calibration["context_std"]
                torch.manual_seed(992+len(report))
                s=sample_posterior(fmpe,x.astype("f4"),256,128,"cuda")
                m=s.mean(1,keepdims=True)
                eig=theta_to_eigenvalues((m+tau*(s-m))*calibration["theta_std"]+calibration["theta_mean"])
                assert np.isfinite(eig).all() and (np.diff(eig,axis=-1)>=0).all()
                cls=(eig>.2).sum(-1);prob=np.stack([(cls==k).mean(1) for k in range(4)],axis=-1)
                np.savez_compressed(out/f"{cap}_{shell}_{edge}.npz",targetid=rows["TARGETID"][take],support=ok,
                    ra=rows["RA"][take],dec=rows["DEC"][take],context=ctx,supported_targetid=rows["TARGETID"][take[ok]],
                    quantiles=np.quantile(eig,[.05,.16,.5,.84,.95],axis=1),class_probability=prob)
                report.append(dict(cap=cap,shell=shell,region=edge,rows=len(take),supported=int(ok.sum())))
    (out/"INTERNAL_PILOT_COMPLETE.json").write_text(json.dumps(report,indent=2))


if __name__=="__main__":
    run(Path(sys.argv[1]))
