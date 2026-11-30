"""Loa v2: sSFR-mass by environment in narrow redshift bins, mass-complete, linear scale, P(class)-weighted.
Descriptive; no catalogue change. Uses Zou CIGALE CG15 mass/SFR joined to the P12-A v2 VAC."""
import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from astropy.io import fits
J = "/pscratch/sd/d/dkololgi/graphweb_desi/outputs/loa_v2_cigale_62261394/join/DESI_LOA_P12A_CIGALE_JOIN.fits"
O = "/pscratch/sd/d/dkololgi/graphweb_desi/outputs/loa_v2_ssfr_env/"
H = "/pscratch/sd/d/dkololgi/graphweb_desi/outputs/loa_mass_complete_20261016_v1/mass_limits.csv"
with fits.open(J, memmap=True) as h:
    t = h[1].data; cols = t.columns.names
    g = lambda k: np.asarray(t[k])
    z = g("Z").astype("f8"); m = g("MASS_CG_15").astype("f8"); sfr = g("SFR_CG_15").astype("f8")
    fr = g("FLUX_R").astype("f8"); ebv = g("EBV").astype("f8"); pw = g("P_WEB").astype("f8")
    ra = g("TARGET_RA" if "TARGET_RA" in cols else "RA").astype("f8"); dec = g("TARGET_DEC" if "TARGET_DEC" in cols else "DEC").astype("f8")
    sup = g("SUPPORTED").astype(bool) if "SUPPORTED" in cols else np.isfinite(pw).all(1)
print("MASS pct", np.nanpercentile(m, [1, 50, 99]), "SFR pct", np.nanpercentile(sfr, [1, 25, 50, 75, 99]), "SFR<0 frac", np.mean(sfr < 0))
logm = np.log10(np.where(m > 0, m, np.nan)) if np.nanmedian(m) > 100 else m
lsfr = sfr if (np.nanmin(sfr) < -1 or np.nanmedian(m) < 100) else np.log10(np.clip(sfr, 1e-5, None))
ssfr = lsfr - logm
rmag = 22.5 - 2.5*np.log10(np.where(fr > 0, fr, np.nan)) - 2.165*ebv
ok = sup & np.isfinite(logm) & np.isfinite(ssfr) & np.isfinite(rmag) & np.isfinite(pw).all(1) & (ssfr > -14) & (ssfr < -7)
print("usable", ok.sum(), "of", len(z), "log sSFR pct", np.nanpercentile(ssfr[ok], [5, 25, 50, 75, 95]))
names = ["Void", "Wall", "Filament", "Knot"]; colors = ["#6a3d9a", "#1b9e77", "#1f78b4", "#d95f02"]
QCUT = -11.0
# Pozzetti-style 95% mass completeness per dz=0.02 (r<19.5, faintest 20%)
edges = np.round(np.arange(.01, .5501, .02), 3); lim = {}
for a, b in zip(edges, edges[1:]):
    s = ok & (z >= a) & (z < b)
    if s.sum() < 2000: continue
    faint = s & (rmag >= np.quantile(rmag[s], .8))
    lim[(a, b)] = float(np.quantile(logm[faint] + .4*(rmag[faint] - 19.5), .95))
try:
    import csv
    hist = [r for r in csv.DictReader(open(H)) if r["population"] == "all"]
    cmp = []
    for (a, b), v in lim.items():
        hs = [float(r["adopted_logmass95"]) for r in hist if float(r["zlo"]) >= a-1e-9 and float(r["zhi"]) <= b+1e-9]
        if hs: cmp.append((a, b, round(v, 3), round(max(hs), 3)))
    print("limit check (mine vs historical max):", cmp)
except Exception as e:
    cmp = str(e)
# jackknife: 48 RA/Dec cells with roughly equal counts (per subset); all statistics from cell sums
NR = 48
def jk_labels(rr, dd):
    db = np.quantile(dd, np.linspace(0, 1, 7)); lab = np.zeros(len(rr), int)
    for i in range(6):
        inb = (dd >= db[i]) & (dd <= db[i+1]); rb = np.quantile(rr[inb], np.linspace(0, 1, 9))
        lab[inb] = i*8 + np.clip(np.searchsorted(rb, rr[inb], side="right")-1, 0, 7)
    return lab
mb = np.arange(9.0, 12.01, .25); NM = len(mb)-1
def cell_sums(sel):
    """sel: bool mask over all rows. Returns W,Q (4,NR,NM) and N (NR,NM)."""
    i = np.flatnonzero(sel); lab = jk_labels(ra[i], dec[i]); jb = np.clip(np.digitize(logm[i], mb)-1, 0, NM-1)
    flat = lab*NM + jb; q = (ssfr[i] < QCUT).astype("f8")
    W = np.stack([np.bincount(flat, weights=pw[i, k], minlength=NR*NM) for k in range(4)]).reshape(4, NR, NM)
    Q = np.stack([np.bincount(flat, weights=pw[i, k]*q, minlength=NR*NM) for k in range(4)]).reshape(4, NR, NM)
    N = np.bincount(flat, minlength=NR*NM).reshape(NR, NM).astype("f8")
    return W, Q, N
def loo(W, Q, N, fn):
    full = fn(W.sum(1), Q.sum(1), N.sum(0))
    vals = np.array([fn(W.sum(1)-W[:, L], Q.sum(1)-Q[:, L], N.sum(0)-N[L]) for L in range(NR)])
    err = np.sqrt((NR-1)/NR*np.nansum((vals-np.nanmean(vals, 0))**2, 0))
    return full, err
# ---------- Figure 1: sSFR-mass planes ----------
ZB = [(.03, .05), (.09, .11), (.15, .17), (.21, .23), (.29, .31), (.39, .41)]
fig, ax = plt.subplots(len(ZB), 4, figsize=(14, 3.0*len(ZB)), sharey=True)
xr, yr = (8.5, 12.0), (-13.0, -8.5)
for i, (a, b) in enumerate(ZB):
    s = ok & (z >= a) & (z < b); L = max(v for (aa, bb), v in lim.items() if aa <= a + 1e-9 and bb >= b - 1e-9 or (aa < b and bb > a))
    for k in range(4):
        Hh, _, _ = np.histogram2d(logm[s], ssfr[s], bins=[np.linspace(*xr, 71), np.linspace(*yr, 61)], weights=pw[s, k])
        A = ax[i, k]; A.imshow(Hh.T/Hh.sum(), origin="lower", aspect="auto", extent=[*xr, *yr], cmap="viridis")
        A.axvline(L, color="w", ls="--", lw=1); A.axhline(QCUT, color="w", ls=":", lw=.8)
        if i == 0: A.set_title(names[k])
        if k == 0: A.set_ylabel(f"{a:.2f}≤z<{b:.2f}\nlog sSFR [yr⁻¹]")
        if i == len(ZB)-1: A.set_xlabel("log M★ [M☉]")
        A.text(.03, .05, f"N={int(s.sum()):,}", transform=A.transAxes, color="w", fontsize=7)
fig.suptitle("Loa v2 · CIGALE sSFR vs stellar mass · P(class)-weighted · linear density · dashed: 95% mass completeness · dotted: quenched cut", y=1.0)
fig.tight_layout(); fig.savefig(O+"ssfr_mass_narrow_z.png", dpi=110); plt.close(fig)
# ---------- Figure 2: quenched fraction vs mass by environment, mass-complete ----------
res = dict(qcut=QCUT, mass_limits={f"{a}-{b}": v for (a, b), v in lim.items()}, limit_check=cmp, bins={})
fig, ax = plt.subplots(2, 3, figsize=(14, 8), sharey=True); ax = ax.ravel()
for i, (a, b) in enumerate(ZB):
    s0 = ok & (z >= a) & (z < b); L = max(v for (aa, bb), v in lim.items() if aa < b and bb > a)
    res["bins"][f"{a}-{b}"] = dict(mass_limit=L, rows=int(s0.sum()), curves={})
    W, Q, N = cell_sums(s0 & (logm >= L))
    f, e = loo(W, Q, N, lambda w, q, n: np.where(w > 0, q/np.where(w > 0, w, 1), np.nan))
    ntot = N.sum(0); xs_all = (mb[1:]+mb[:-1])/2; keep = (ntot >= 400) & (mb[:-1] >= L)
    for k in range(4):
        ax[i].errorbar(xs_all[keep], f[k][keep], e[k][keep], color=colors[k], label=names[k], marker="o", ms=3, capsize=2)
        res["bins"][f"{a}-{b}"]["curves"][names[k]] = dict(logM=xs_all[keep].tolist(), fq=f[k][keep].tolist(), err=e[k][keep].tolist())
    ax[i].set(title=f"{a:.2f}≤z<{b:.2f} (logM★≥{L:.2f})", xlabel="log M★"); ax[i].grid(alpha=.3)
ax[0].set_ylabel(f"quenched fraction (log sSFR<{QCUT:.0f})"); ax[3].set_ylabel(ax[0].get_ylabel()); ax[0].legend()
fig.suptitle("Loa v2 · quenched fraction at fixed mass by environment · mass-complete · 48-region jackknife errors")
fig.tight_layout(); fig.savefig(O+"quenched_fraction_vs_mass.png", dpi=110); plt.close(fig)
# ---------- Figure 3: knot-void and filament-void, mass-matched, vs z ----------
diff = {n: ([], [], []) for n in ("Knot", "Filament", "Wall")}
def mm(k):
    def fn(w, q, n):
        good = (n >= 100) & (w[k] > 0) & (w[0] > 0)
        d = q[k]/np.where(w[k] > 0, w[k], 1) - q[0]/np.where(w[0] > 0, w[0], 1)
        return float((n[good]*d[good]).sum()/n[good].sum()) if good.any() else np.nan
    return fn
for (a, b), Lm in sorted(lim.items()):
    s0 = ok & (z >= a) & (z < b) & (logm >= Lm)
    if s0.sum() < 3000: continue
    W, Q, N = cell_sums(s0)
    for n, k in (("Knot", 3), ("Filament", 2), ("Wall", 1)):
        f, e = loo(W, Q, N, mm(k)); diff[n][0].append((a+b)/2); diff[n][1].append(100*float(f)); diff[n][2].append(100*float(e))
fig, A = plt.subplots(figsize=(7, 4.5))
for n, c in (("Knot", colors[3]), ("Filament", colors[2]), ("Wall", colors[1])):
    A.errorbar(diff[n][0], diff[n][1], diff[n][2], color=c, marker="o", ms=3, capsize=2, label=f"{n} − Void")
A.axhline(0, color="k", lw=.8); A.set(xlabel="z (Δz=0.02 bins, each above its own mass limit)", ylabel="Δ quenched fraction [pp], mass-matched")
A.legend(); A.grid(alpha=.3); A.set_title("Loa v2 · environmental quenching excess at fixed mass")
fig.tight_layout(); fig.savefig(O+"quenched_excess_vs_z.png", dpi=110); plt.close(fig)
res["mass_matched_excess_pp"] = {n: dict(z=v[0], value=v[1], err=v[2]) for n, v in diff.items()}
json.dump(res, open(O+"SSFR_ENV.json", "w"), indent=1)
print(json.dumps(res["mass_matched_excess_pp"], indent=0)[:3000])
