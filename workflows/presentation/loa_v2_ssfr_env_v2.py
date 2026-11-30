"""Loa v2 environment vs CIGALE sSFR, v2 figures. Descriptive; catalogue unchanged.
Adjacent redshift bins only. Mass completeness: Pozzetti 95% limits per dz=0.01 (r<19.5, faintest 20%);
a coarse bin uses the max limit of its sub-bins. Environment weights are P_WEB class probabilities.
Errors: 48-region RA/Dec delete-one jackknife (regions recomputed per subset)."""
import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from astropy.io import fits
J = "/pscratch/sd/d/dkololgi/graphweb_desi/outputs/loa_v2_cigale_62261394/join/DESI_LOA_P12A_CIGALE_JOIN.fits"
O = "/pscratch/sd/d/dkololgi/graphweb_desi/outputs/loa_v2_ssfr_env_v2/"
with fits.open(J, memmap=True) as h:
    t = h[1].data; g = lambda k: np.asarray(t[k])
    z = g("Z").astype("f8"); logm = np.log10(np.clip(g("MASS_CG_15").astype("f8"), 1, None))
    lsfr = np.log10(np.clip(g("SFR_CG_15").astype("f8"), 1e-5, None))
    rmag = 22.5 - 2.5*np.log10(np.clip(g("FLUX_R").astype("f8"), 1e-9, None)) - 2.165*g("EBV").astype("f8")
    pw = g("P_WEB").astype("f8"); cols = t.columns.names; ra = g("TARGET_RA" if "TARGET_RA" in cols else "RA").astype("f8"); dec = g("TARGET_DEC" if "TARGET_DEC" in cols else "DEC").astype("f8")
    sup = g("SUPPORTED").astype(bool)
ssfr = lsfr - logm; QCUT = -11.0
ok = sup & np.isfinite(pw).all(1) & (ssfr > -14) & (ssfr < -7) & np.isfinite(rmag) & (logm > 6)
names = ["Void", "Wall", "Filament", "Knot"]; colors = ["#6a3d9a", "#1b9e77", "#1f78b4", "#d95f02"]
fine = np.round(np.arange(.01, .5501, .01), 3); flim = {}
for a, b in zip(fine, fine[1:]):
    s = ok & (z >= a) & (z < b)
    faint = s & (rmag >= np.quantile(rmag[s], .8))
    flim[(a, b)] = float(np.quantile(logm[faint] + .4*(rmag[faint] - 19.5), .95))
def limit(a, b): return max(v for (aa, bb), v in flim.items() if aa >= a - 1e-9 and bb <= b + 1e-9)
NR = 48
def jk_labels(rr, dd):
    db = np.quantile(dd, np.linspace(0, 1, 7)); lab = np.zeros(len(rr), int)
    for i in range(6):
        inb = (dd >= db[i]) & (dd <= db[i+1]); rb = np.quantile(rr[inb], np.linspace(0, 1, 9))
        lab[inb] = i*8 + np.clip(np.searchsorted(rb, rr[inb], side="right")-1, 0, 7)
    return lab
def cell_sums(sel, medges):
    i = np.flatnonzero(sel & (logm >= medges[0]) & (logm < medges[-1])); NM = len(medges)-1
    lab = jk_labels(ra[i], dec[i]); jb = np.clip(np.digitize(logm[i], medges)-1, 0, NM-1); flat = lab*NM + jb
    q = (ssfr[i] < QCUT).astype("f8")
    W = np.stack([np.bincount(flat, weights=pw[i, k], minlength=NR*NM) for k in range(4)]).reshape(4, NR, NM)
    Q = np.stack([np.bincount(flat, weights=pw[i, k]*q, minlength=NR*NM) for k in range(4)]).reshape(4, NR, NM)
    N = np.bincount(flat, minlength=NR*NM).reshape(NR, NM).astype("f8")
    return W, Q, N
def loo(W, Q, N, fn):
    full = fn(W.sum(1), Q.sum(1), N.sum(0))
    vals = np.array([fn(W.sum(1)-W[:, L], Q.sum(1)-Q[:, L], N.sum(0)-N[L]) for L in range(NR)])
    return full, np.sqrt((NR-1)/NR*np.nansum((vals-np.nanmean(vals, 0))**2, 0))
frac = lambda w, q, n: q/np.where(w > 0, w, np.nan)
def matched(k, nmin=50):
    def fn(w, q, n):
        d = frac(w, q, n)[k] - frac(w, q, n)[0]; good = (n >= nmin) & np.isfinite(d)
        return float((n[good]*d[good]).sum()/n[good].sum()) if good.any() else np.nan
    return fn
def raw(k):  # no mass matching: pool all masses in the window
    return lambda w, q, n: float(q[k].sum()/w[k].sum() - q[0].sum()/w[0].sum())
res = dict(qcut=QCUT, fine_limits={f"{a}-{b}": v for (a, b), v in flim.items()})
# ---------- Fig 1/2: adjacent dz=0.05 bins ----------
ZB = [(.01, .05)] + [(round(a, 2), round(a+.05, 2)) for a in np.arange(.05, .5001, .05)]
fig, ax = plt.subplots(len(ZB), 4, figsize=(13, 2.4*len(ZB)), sharex=True, sharey=True)
xr, yr = (8.5, 12.0), (-13.0, -8.5)
for i, (a, b) in enumerate(ZB):
    s = ok & (z >= a) & (z < b); L = limit(a, b)
    for k in range(4):
        H, _, _ = np.histogram2d(logm[s], ssfr[s], bins=[np.linspace(*xr, 71), np.linspace(*yr, 61)], weights=pw[s, k])
        A = ax[i, k]; A.imshow(H.T/H.sum(), origin="lower", aspect="auto", extent=[*xr, *yr], cmap="viridis")
        A.axvline(L, color="w", ls="--", lw=1); A.axhline(QCUT, color="w", ls=":", lw=.8)
        if i == 0: A.set_title(names[k])
        if k == 0: A.set_ylabel(f"{a:.2f}–{b:.2f}\nlog sSFR")
        if k == 3: A.text(.97, .05, f"N={int(s.sum()):,}", transform=A.transAxes, color="w", fontsize=7, ha="right")
for k in range(4): ax[-1, k].set_xlabel("log M★ [M☉]")
fig.suptitle("Loa v2 · CIGALE sSFR vs M★ · adjacent Δz=0.05 bins · P(class)-weighted, linear · dashed: 95% mass limit (bin maximum)", y=1.0)
fig.tight_layout(); fig.savefig(O+"ssfr_mass_adjacent_z.png", dpi=100); plt.close(fig)
mq = np.arange(8.5, 12.01, .25); xm = (mq[1:]+mq[:-1])/2
fig, ax = plt.subplots(3, 4, figsize=(15, 10), sharey=True); ax = ax.ravel(); res["fq_by_zbin"] = {}
for i, (a, b) in enumerate(ZB):
    L = limit(a, b); W, Q, N = cell_sums(ok & (z >= a) & (z < b), mq)
    f, e = loo(W, Q, N, frac); keep = (N.sum(0) >= 200) & (mq[:-1] >= L - 1e-9)
    for k in range(4):
        ax[i].errorbar(xm[keep], f[k][keep], e[k][keep], color=colors[k], marker="o", ms=3, capsize=2, label=names[k])
    ax[i].set(title=f"{a:.2f}≤z<{b:.2f} · log M★≥{L:.2f}", xlim=(8.6, 12)); ax[i].grid(alpha=.3)
    res["fq_by_zbin"][f"{a}-{b}"] = dict(limit=L, logM=xm[keep].tolist(), **{n: f[k][keep].tolist() for k, n in enumerate(names)})
ax[0].legend(); ax[-1].axis("off")
for A in ax[::4]: A.set_ylabel("quenched fraction")
for A in ax[7:11]: A.set_xlabel("log M★")
fig.suptitle("Loa v2 · quenched fraction (log sSFR<−11) vs mass by environment · adjacent Δz=0.05 bins · complete masses only")
fig.tight_layout(); fig.savefig(O+"quenched_fraction_adjacent_z.png", dpi=100); plt.close(fig)
# ---------- Fig 3: excess vs z in fixed mass slices (Option A) ----------
SL = [(9.0, 9.5), (9.5, 10.0), (10.0, 10.5), (10.5, 10.75), (10.75, 11.0), (11.0, 11.25), (11.25, 11.5)]
DZ = np.round(np.arange(.01, .5501, .02), 3); scol = plt.cm.viridis(np.linspace(0, .9, len(SL)))
fig, ax = plt.subplots(1, 3, figsize=(16, 5), sharey=True); res["slices"] = {}
for c, (lo, hi) in zip(scol, SL):
    sub = np.round(np.arange(lo, hi+1e-9, .05), 3)  # 0.05-dex matching inside the slice
    out = {n: ([], [], []) for n in names[1:]}
    for a, b in zip(DZ, DZ[1:]):
        if limit(a, b) > lo: continue  # slice must be complete over this whole z bin
        sel = ok & (z >= a) & (z < b)
        if (sel & (logm >= lo) & (logm < hi)).sum() < 1500: continue
        W, Q, N = cell_sums(sel, sub)
        for k, n in ((3, "Knot"), (2, "Filament"), (1, "Wall")):
            f, e = loo(W, Q, N, matched(k)); out[n][0].append((a+b)/2); out[n][1].append(100*f); out[n][2].append(100*e)
    for j, n in enumerate(("Knot", "Filament", "Wall")):
        if out[n][0]: ax[j].errorbar(out[n][0], out[n][1], out[n][2], color=c, marker="o", ms=3, capsize=2, label=f"{lo}–{hi}")
    res["slices"][f"{lo}-{hi}"] = {n: dict(z=v[0], pp=v[1], err=v[2]) for n, v in out.items()}
for j, n in enumerate(("Knot", "Filament", "Wall")):
    ax[j].axhline(0, color="k", lw=.8); ax[j].set(title=f"{n} − Void", xlabel="z (adjacent Δz=0.02 bins)"); ax[j].grid(alpha=.3)
ax[0].set_ylabel("Δ quenched fraction [pp] at fixed M★"); ax[0].legend(title="log M★ slice", fontsize=8)
fig.suptitle("Loa v2 · environmental quenching excess in fixed stellar-mass slices · each slice shown only where mass-complete")
fig.tight_layout(); fig.savefig(O+"quenched_excess_fixed_mass.png", dpi=110); plt.close(fig)
# ---------- raw vs matched, to show why matching matters ----------
res["raw_vs_matched"] = {}
for (a, b) in ZB:
    L = limit(a, b); me = np.round(np.arange(np.ceil(L*20)/20, 12.0001, .05), 3)
    W, Q, N = cell_sums(ok & (z >= a) & (z < b), me)
    rk, _ = loo(W, Q, N, raw(3)); mk, _ = loo(W, Q, N, matched(3))
    mean_m = [float(np.average(logm[(ok & (z >= a) & (z < b) & (logm >= me[0]))], weights=pw[ok & (z >= a) & (z < b) & (logm >= me[0]), k])) for k in (0, 3)]
    res["raw_vs_matched"][f"{a}-{b}"] = dict(limit=L, raw_knot_minus_void_pp=100*rk, matched_pp=100*mk, mean_logM_void=mean_m[0], mean_logM_knot=mean_m[1])
json.dump(res, open(O+"SSFR_ENV_V2.json", "w"), indent=1)
print(json.dumps(res["raw_vs_matched"], indent=0))
for s, v in res["slices"].items(): print(s, "knot", [(round(zz, 2), round(p, 1), round(e, 1)) for zz, p, e in zip(*[v["Knot"][x] for x in ("z", "pp", "err")])])
