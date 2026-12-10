"""Pares muito proximos (0,2-2,5") no catalogo multibanda: binaria larga real ou estrela partida pelo detector?

Testes (amostra: fontes pontuais, flags 0, AB_F158 < --maglim, com F129 e F184):
 1. xi(theta) de Landy-Szalay contra nulo de densidade suavizada -> fracao de pares em excesso f = xi/(1+xi).
 2. Cor: fontes partidas tem as duas metades com a MESMA cor (mesma estrela). Fracao de pares com |z|<2 em
    cor F129-F184 e F158-F213, contra pares de referencia (--ref, quase todos nao relacionados). Deconvolve P_exc.
 3. Forma: sharpness, psf_gof, fwhm medios do par vs. referencia. 4. Duplicata: os dois membros casaram com a MESMA fonte F129 (mag igual).
Saidas: tabela em stdout, outputs/close_pairs/summary.csv e candidatos.csv. Uso: python scripts/close_pairs.py
"""
import argparse, os
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from scipy.ndimage import gaussian_filter

EDGES = np.array([0.2, 0.3, 0.4, 0.5, 0.7, 1.0, 1.5, 2.5])


def load(maglim):
    d = pd.read_parquet("outputs/catalog/gc_multiband_v1.parquet")
    d = d[(d.warning_flags == 0) & (~d.is_extended) & (d.ab_f158 < maglim) & d.ab_f129.notna() & d.ab_f184.notna()].reset_index(drop=True)
    ra0, de0 = d.ra.median(), d.dec.median()
    d["x"] = (d.ra - ra0) * np.cos(np.radians(de0)) * 3600; d["y"] = (d.dec - de0) * 3600
    d["c1"] = d.ab_f129 - d.ab_f184; d["e1"] = np.hypot(d.aberr_f129, d.aberr_f184)
    d["c2"] = d.ab_f158 - d.ab_f213; d["e2"] = np.hypot(d.aberr_f158, d.aberr_f213)
    return d


def xi_ls(P, edges, rng, nrand=5, bs=3.0, sig=10):
    n = len(P); xe = np.arange(P[:, 0].min(), P[:, 0].max() + bs, bs); ye = np.arange(P[:, 1].min(), P[:, 1].max() + bs, bs)
    H, _, _ = np.histogram2d(P[:, 0], P[:, 1], [xe, ye]); S = gaussian_filter(H, sig) * (gaussian_filter((H > 0).astype(float), sig) > .5)
    ii, jj = np.unravel_index(rng.choice(S.size, size=nrand * n, p=(S / S.sum()).ravel()), S.shape)
    R = np.c_[xe[ii] + rng.uniform(0, bs, nrand * n), ye[jj] + rng.uniform(0, bs, nrand * n)]
    tD, tR = cKDTree(P), cKDTree(R); m = len(R)
    DD = np.diff(tD.count_neighbors(tD, edges)) / 2; RR = np.diff(tR.count_neighbors(tR, edges)) / 2; DR = np.diff(tD.count_neighbors(tR, edges))
    xi = (DD / (n * (n - 1) / 2) - 2 * DR / (n * m) + RR / (m * (m - 1) / 2)) / (RR / (m * (m - 1) / 2))
    return xi, DD


def pair_stats(d, pr):
    a, b = d.iloc[pr[:, 0]].reset_index(drop=True), d.iloc[pr[:, 1]].reset_index(drop=True)
    z1 = (a.c1 - b.c1) / np.hypot(a.e1, b.e1); z2 = (a.c2 - b.c2) / np.hypot(a.e2, b.e2)
    out = dict(n=len(pr),
               p_col1=np.nanmean(np.abs(z1) < 2), p_col2=np.nanmean(np.abs(z2) < 2),
               sharp=np.nanmedian((a.sharpness + b.sharpness) / 2), gof=np.nanmedian((a.psf_gof + b.psf_gof) / 2),
               fwhm=np.nanmedian((a.fwhm + b.fwhm) / 2), dup129=np.mean(a.ab_f129.values == b.ab_f129.values),
               dmag=np.median(np.abs(a.ab_f158 - b.ab_f158)))
    return out, a, b, z1, z2


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--maglim", type=float, default=19.0); ap.add_argument("--ref", type=float, nargs=2, default=[4.0, 8.0])
    a = ap.parse_args(); rng = np.random.default_rng(1)
    d = load(a.maglim); P = d[["x", "y"]].to_numpy(); t = cKDTree(P)
    print(f"amostra: {len(d)} fontes (AB_F158<{a.maglim}, flags 0, pontuais, com F129+F184)")
    xi, DD = xi_ls(P, np.r_[EDGES, 0.0][:-1] if False else EDGES, rng)
    ref = t.query_pairs(a.ref[1], output_type="ndarray"); s = np.hypot(*(P[ref[:, 0]] - P[ref[:, 1]]).T); ref = ref[s >= a.ref[0]]
    R, *_ = pair_stats(d, ref); rows = []
    print(f"referencia {a.ref[0]}-{a.ref[1]}\": n={R['n']} P(cor1)={R['p_col1']:.2f} P(cor2)={R['p_col2']:.2f} sharp={R['sharp']:.3f} gof={R['gof']:.3f} fwhm={R['fwhm']:.2f} dup129={R['dup129']:.3f}")
    print("\n| sep (\") | pares | xi | f_exc | P(cor1) obs | P(cor1) exc | P(cor2) obs | P(cor2) exc | sharp | gof | fwhm | dup F129 |\n|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    allp = t.query_pairs(EDGES[-1], output_type="ndarray"); sp = np.hypot(*(P[allp[:, 0]] - P[allp[:, 1]]).T)
    for lo, hi, x, n in zip(EDGES[:-1], EDGES[1:], xi, DD):
        pr = allp[(sp >= lo) & (sp < hi)]; S, *_ = pair_stats(d, pr); f = x / (1 + x) if x > 0 else 0.0
        dec = lambda o, r: (o - (1 - f) * r) / f if f > 0.05 else np.nan
        rows.append(dict(lo=lo, hi=hi, n=S["n"], xi=x, f_exc=f, p1=S["p_col1"], p1_exc=dec(S["p_col1"], R["p_col1"]), p2=S["p_col2"], p2_exc=dec(S["p_col2"], R["p_col2"]),
                         sharp=S["sharp"], gof=S["gof"], fwhm=S["fwhm"], dup=S["dup129"]))
        r = rows[-1]; print(f"| {lo}-{hi} | {r['n']} | {x:+.2f} | {f:.2f} | {r['p1']:.2f} | {r['p1_exc']:.2f} | {r['p2']:.2f} | {r['p2_exc']:.2f} | {r['sharp']:.3f} | {r['gof']:.3f} | {r['fwhm']:.2f} | {r['dup']:.3f} |")
    os.makedirs("outputs/close_pairs", exist_ok=True); pd.DataFrame(rows).to_csv("outputs/close_pairs/summary.csv", index=False)
    # candidatos: separacao 0.4-2.5", cores diferentes (|z|>3 em ambas), F129 resolvido em duas fontes, magnitudes comparaveis
    k = (sp >= 0.4); pr = allp[k]; _, A, B, z1, z2 = pair_stats(d, pr)
    ok = (np.abs(z1) > 3) & (np.abs(z2) > 3) & (A.ab_f129.values != B.ab_f129.values) & (np.abs(A.ab_f158 - B.ab_f158) < 1.5)
    c = pd.DataFrame(dict(id_a=A.id[ok], id_b=B.id[ok], sep_arcsec=sp[k][ok.values], ab_a=A.ab_f158[ok], ab_b=B.ab_f158[ok], col1_a=A.c1[ok], col1_b=B.c1[ok], z_col1=z1[ok], z_col2=z2[ok]))
    c.to_csv("outputs/close_pairs/candidatos.csv", index=False); print(f"\ncandidatos (sep>=0,4\", cores distintas em 2 indices, F129 resolvido, dmag<1,5): {len(c)}")


if __name__ == "__main__":
    main()
