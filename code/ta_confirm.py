"""261212TA - reproducible pipeline for every number in the manuscript.

Usage:  python ta_confirm.py [task ...]      (no task = all tasks in order)
Resume: each task writes results_json/<task>.json and is skipped if it exists.
Caches: facility matrices and neighbour lists are cached as npz in ROOT.
Parallel: permutation and split loops use a process pool (workers = CPU count).
Progress: timestamped lines per task and per block of iterations.
"""
import os, sys, json, time, re
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from scipy.special import betaln
from scipy.optimize import minimize_scalar
from concurrent.futures import ProcessPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ta_core as tc

ROOT = tc.ROOT; RES = f"{ROOT}/results_json"; os.makedirs(RES, exist_ok=True)
SEED = 261212; R4 = 4.0; NW = os.cpu_count() or 2
WIN = np.array(tc.WIN); THU = np.array(tc.THU); OTH = np.array(tc.OTH)
NB, NP, NS = 2000, 500, 50


def log(*a): print(time.strftime('%H:%M:%S'), *a, flush=True)
def done(t): return os.path.exists(f"{RES}/{t}.json")
def save(t, d):
    json.dump(d, open(f"{RES}/{t}.json", "w"), indent=1, ensure_ascii=False, default=float); log('saved', t)
def load(t): return json.load(open(f"{RES}/{t}.json"))


# ------------------------------------------------------------------ inputs
_M = None
def mesh():
    global _M
    if _M is None:
        c = f"{ROOT}/mesh_cells_gc.npz"
        if os.path.exists(c):
            z = np.load(c); _M = {k: z[k] for k in z.files}
        else:
            M = tc.mesh_table()
            _M = dict(P=tc.km(M.lat.values, M.lon.values), pop=M.T001142001.values.astype(float),
                      p014=M.T001142004.values.astype(float), p65=M.T001142019.values.astype(float),
                      lat=M.lat.values, lon=M.lon.values)
            np.savez_compressed(c, **_M)
    return _M


def build_open_cols(hrs, dept, kind='診療', exact=False, strict=False):
    """Weekly open matrix (n, 7, 48). Slot open if a session fully covers it; midnight spill handled."""
    h = hrs[hrs['診療科目名'] == dept] if exact else hrs[hrs['診療科目名'].str.contains(dept, na=False, regex=True)]
    ids = h.ID.unique(); idx = {k: i for i, k in enumerate(ids)}
    O = np.zeros((len(ids), 7, 48), bool); row = h.ID.map(idx).values
    for d, day in enumerate(tc.DAYS):
        a = h[f'{day}_{kind}開始時間'].map(tc.tmin).values; b = h[f'{day}_{kind}終了時間'].map(tc.tmin).values
        for i, x, y in zip(row, a, b):
            if x is None or y is None or pd.isna(x) or pd.isna(y): continue
            x = int(x); y = int(y)
            if strict and (x == y or (y - x) % 1440 >= 720): continue  # S5: implausible sessions dropped
            if y <= x: y += 1440
            for s in range(48):
                s0 = s * 30; s1 = s0 + 30
                if x <= s0 and y >= s1: O[i, d, s] = True
                if y > 1440 and s1 <= y - 1440: O[i, (d + 1) % 7, s] = True
    return ids, O


def holiday_open(hrs, ids, dept):
    h = hrs[hrs['診療科目名'].str.contains(dept, na=False, regex=True)]
    idx = {k: i for i, k in enumerate(ids)}; H = np.zeros((len(ids), 48), bool)
    for i, x, y in zip(h.ID.map(idx).values, h['祝_診療開始時間'].map(tc.tmin).values, h['祝_診療終了時間'].map(tc.tmin).values):
        if pd.isna(i) or x is None or y is None or pd.isna(x) or pd.isna(y): continue
        x = int(x); y = int(y); y = y + 1440 if y <= x else y
        for s in range(48):
            if x <= s * 30 and y >= s * 30 + 30: H[int(i), s] = True
    return H


def facilities(date='20260601', dept='内科', kind='診療', exact=False, hospitals=False, strict=False):
    tag = f"{date}_{'x' if exact else 'a'}{dept}_{kind}_{'h' if hospitals else 'c'}{'_strict' if strict else ''}"
    cache = f"{ROOT}/fac_{tag}.npz"
    if os.path.exists(cache):
        z = np.load(cache, allow_pickle=True); return {k: z[k] for k in z.files}
    pre, nm = ('01', 'hospital') if hospitals else ('02', 'clinic')
    fac = tc.readzip(f"{tc.R}/navii/{pre}-1_{nm}_facility_info_{date}.zip").drop_duplicates('ID').set_index('ID')
    hrs = tc.readzip(f"{tc.R}/navii/{pre}-2_{nm}_speciality_hours_{date}.zip")
    ids, O = build_open_cols(hrs, dept, kind, exact, strict)
    n_listed = len(ids); keep = O.any((1, 2)); ids, O = ids[keep], O[keep]
    f = fac.reindex(ids)
    C = np.c_[pd.to_numeric(f['所在地座標（緯度）'], errors='coerce'), pd.to_numeric(f['所在地座標（経度）'], errors='coerce')]
    ok = ~np.isnan(C).any(1)
    Hd = holiday_open(hrs, ids, dept) if (kind == '診療' and not exact) else np.zeros((len(ids), 48), bool)
    nth = np.zeros((len(ids), 7), float)  # share of weeks closed by nth-week flags (S1), 0 = closed in official coding
    for d, day in enumerate(tc.DAYS):
        cnt = 0
        for w in range(1, 6):
            col = f'決まった週に休診（定期週）第{w}週（{day}）'
            if col in f.columns: cnt = cnt + (f[col].astype(str).str.strip() == '0').astype(int).values
        nth[:, d] = cnt / 5.0
    out = dict(ids=ids[ok], O=O[ok], C=C[ok], H=Hd[ok], nth=nth[ok],
               pref=f['都道府県コード'].astype(str).str.zfill(2).values[ok],
               muni=(f['都道府県コード'].astype(str).str.zfill(2) + f['市区町村コード'].astype(str).str.zfill(3)).values[ok],
               n_listed=np.array(n_listed), n_any_slot=np.array(int(keep.sum())), n_final=np.array(int(ok.sum())),
               n_facility_file=np.array(len(fac)))
    np.savez_compressed(cache, **out); return out


def merge(a, b):
    return {k: (np.concatenate([a[k], b[k]]) if np.ndim(a[k]) else a[k] + b[k]) for k in a}


def neighbours(F, r, tag):
    """CSR neighbour lists of clinics within r km of each cell (cached)."""
    cache = f"{ROOT}/nbgc_{tag}_{r}.npz"  # great-circle (D-09)
    if os.path.exists(cache):
        z = np.load(cache); return z['ptr'], z['ind']
    P = mesh()['P']; tree = cKDTree(tc.km(F['C'][:, 0], F['C'][:, 1]))
    ptr = np.zeros(len(P) + 1, np.int64); parts = []
    step = 50000 if r <= 4 else 5000  # Python neighbour lists are large at long radii: small chunks
    for a in range(0, len(P), step):
        nb = tree.query_ball_point(P[a:a + step], tc.chord(r))
        ln = np.fromiter((len(x) for x in nb), np.int64, len(nb)); ptr[a + 1:a + 1 + len(nb)] = ln
        parts.append(np.fromiter((j for x in nb for j in x), np.int32, int(ln.sum()))); del nb
        if (a // step) % max(1, 50000 // step) == 0: log(f'  neighbours {tag} r={r}: {min(a + step, len(P))}/{len(P)}')
    ptr = np.cumsum(ptr); ind = np.concatenate(parts)
    np.savez(cache, ptr=ptr, ind=ind); return ptr, ind


def or_reduce(bits, ptr, ind, chunk=100000):
    """bits: (n_fac, w) uint64 packed schedule; per-cell OR, chunked over cells (cells with k=0 -> 0)."""
    n = len(ptr) - 1; out = np.zeros((n, bits.shape[1]), np.uint64)
    bounds = [0]
    while bounds[-1] < n:  # chunks capped at `chunk` cells and 4 million neighbour entries
        a = bounds[-1]; b = min(n, a + chunk, max(a + 1, int(np.searchsorted(ptr, ptr[a] + 4_000_000, 'right') - 1)))
        bounds.append(b)
    for a, b in zip(bounds[:-1], bounds[1:]):
        p0, p1 = ptr[a], ptr[b]
        if p1 == p0: continue
        k = np.diff(ptr[a:b + 1]); nz = k > 0
        starts = (ptr[a:b][nz] - p0)
        out[a:b][nz] = np.bitwise_or.reduceat(bits[ind[p0:p1]], starts, axis=0)
    return out


def pack(Ob):
    """Pack boolean (n, S) into uint64 words."""
    n, S = Ob.shape; W = (S + 63) // 64; out = np.zeros((n, W), np.uint64)
    for w in range(W):
        blk = Ob[:, w * 64:(w + 1) * 64]
        out[:, w] = (blk.astype(np.uint64) << np.arange(blk.shape[1], dtype=np.uint64)).sum(1, dtype=np.uint64)
    return out


def unpack(B, S):
    out = np.zeros((len(B), S), bool)
    for s in range(S): out[:, s] = (B[:, s // 64] >> np.uint64(s % 64)) & np.uint64(1)
    return out


def slot_access(F, ptr, ind, O=None):
    O = F['O'] if O is None else O
    flat = O.reshape(len(O), -1)
    return unpack(or_reduce(pack(flat), ptr, ind), 336)


# ------------------------------------------------------------------ statistics
def cell_cluster(Fall):
    """Municipality of the nearest clinic (any department) for each cell: bootstrap cluster."""
    c = f"{ROOT}/cell_muni_gc.npy"
    if os.path.exists(c): return np.load(c, allow_pickle=True)
    P = mesh()['P']; tree = cKDTree(tc.km(Fall['C'][:, 0], Fall['C'][:, 1]))
    _, j = tree.query(P); cm = Fall['muni'][j]; np.save(c, cm); return cm


def h1h4_parts(slot, static, w):
    """Per-cell pieces so that H1 and H4 are ratios of cluster sums."""
    oth = slot[:, OTH].mean(1); thu = slot[:, THU].mean(1)
    Gc = 1 - slot[:, WIN].mean(1)
    idx = np.where(static)[0]; t = np.full(len(w), -1); t[idx] = pd.qcut(w[idx], 3, labels=False, duplicates='drop')
    return dict(w=w, oth=w * oth, thu=w * thu, lo_w=w * (t == 0), lo_g=w * Gc * (t == 0), hi_w=w * (t == 2), hi_g=w * Gc * (t == 2))


def h1h4_from(S):
    h1 = (S['oth'] - S['thu']) / S['w'] * 100
    h4 = (S['lo_g'] / S['lo_w'] - S['hi_g'] / S['hi_w']) * 100
    return h1, h4


def bootstrap_h1h4(parts, clus, nb=NB, seed=SEED):
    u, inv = np.unique(clus, return_inverse=True)
    agg = {k: np.bincount(inv, v, len(u)) for k, v in parts.items()}
    rng = np.random.default_rng(seed); h1s, h4s = [], []
    for b in range(nb):
        cnt = np.bincount(rng.integers(0, len(u), len(u)), minlength=len(u))
        S = {k: (v * cnt).sum() for k, v in agg.items()}; a, c = h1h4_from(S); h1s.append(a); h4s.append(c)
    S = {k: v.sum() for k, v in agg.items()}; h1, h4 = h1h4_from(S)
    q = lambda x: [float(np.percentile(x, 0.5)), float(np.percentile(x, 99.5))]
    return dict(H1=float(h1), H1_ci=q(h1s), H4=float(h4), H4_ci=q(h4s), clusters=int(len(u)))


def summary(F, r=R4, tag='prim', w=None, O=None, boot=False, clus=None):
    m = mesh(); w = m['pop'] if w is None else w
    ptr, ind = neighbours(F, r, tag); k = np.diff(ptr); static = k > 0
    slot = slot_access(F, ptr, ind, O)
    cov = (w[:, None] * slot).sum(0) / w.sum() * 100
    out = dict(static=float((w * static).sum() / w.sum() * 100))
    parts = h1h4_parts(slot, static, w)
    if boot: out.update(bootstrap_h1h4(parts, clus))
    else:
        h1, h4 = h1h4_from({kk: v.sum() for kk, v in parts.items()}); out.update(H1=float(h1), H4=float(h4))
    out['meanG_W'] = float(out['static'] - cov[WIN].mean())
    return out, slot, k, cov


# ---- H2 permutation null
def _perm_block(args):
    seeds, groups, bits, ptr, ind, w2, nz = args
    res = []
    for s in seeds:
        rng = np.random.default_rng(s); perm = np.arange(len(bits))
        for g in groups:
            perm[g] = g[rng.permutation(len(g))]
        acc = or_reduce(bits[perm], ptr, ind)
        closed = 102 - popcount(acc)
        res.append(float((w2 * closed[nz]).sum() / (w2.sum() * 102)))
    return res


def popcount(B):
    c = np.zeros(len(B), np.int64)
    for w in range(B.shape[1]):
        x = B[:, w].copy()
        for _ in range(64):
            c += (x & np.uint64(1)).astype(np.int64); x >>= np.uint64(1)
    return c


def synchrony(F, ptr, ind, groupkey, nperm=NP, seed=SEED):
    w = mesh()['pop']; k = np.diff(ptr); nz2 = k >= 2
    bits = pack(F['O'].reshape(len(F['O']), -1)[:, WIN])
    acc = or_reduce(bits, ptr, ind); closed = 102 - popcount(acc)
    obs = float((w[nz2] * closed[nz2]).sum() / (w[nz2].sum() * 102))
    groups = [np.where(groupkey == g)[0] for g in np.unique(groupkey)]
    rng = np.random.default_rng(seed); seeds = rng.integers(0, 2**31, nperm)
    blocks = np.array_split(seeds, max(1, NW * 4)); null = []
    with ProcessPoolExecutor(NW) as ex:
        for i, r in enumerate(ex.map(_perm_block, [(b, groups, bits, ptr, ind, w[nz2], nz2) for b in blocks])):
            null += r; log(f'  permutations {len(null)}/{nperm}')
    null = np.array(null)
    return dict(obs=obs * 100, null_mean=float(null.mean() * 100), null_lo=float(np.percentile(null, 0.5) * 100),
                null_hi=float(np.percentile(null, 99.5) * 100), S=float(obs / null.mean()),
                P=float((1 + (null >= obs).sum()) / (1 + nperm)), nperm=int(nperm))


# ---- H3 beta-binomial law
def h3_table(F, ptr, ind, kmax=20, kmin=2, cellpref=True):
    """Aggregated likelihood table. Each (cell, W-slot) row has k, all-closed indicator A and
    p = prefecture- and slot-specific open share; the likelihood depends only on (pref, slot, k, A),
    so rows are collapsed to counts (exact). Also returns per-cell keys for cluster bootstrap."""
    k = np.diff(ptr); sel = np.where((k >= kmin) & (k <= kmax))[0]
    Ow = F['O'].reshape(len(F['O']), -1)[:, WIN]
    pu, pinv = np.unique(F['pref'], return_inverse=True)
    pshare = np.vstack([Ow[pinv == i].mean(0) for i in range(len(pu))])  # pref x 102
    if cellpref:
        cpref = np.array([c[:2] for c in cell_cluster(facilities(dept='.'))])[sel]
        lut = {q: i for i, q in enumerate(pu)}; cp = np.array([lut.get(c, -1) for c in cpref])
        bad = cp < 0; cp[bad] = pinv[ind[ptr[sel[bad]]]]
    else:
        cp = pinv[ind[ptr[sel]]]
    A = ~unpack(or_reduce(pack(Ow), ptr, ind)[sel], 102)           # cells x 102
    kk = k[sel]; npf = len(pu); K = kmax + 1
    # key = ((pref*102 + slot)*K + k)*2 + A
    key = (((cp[:, None] * 102 + np.arange(102)[None, :]) * K + kk[:, None]) * 2 + A).ravel()
    n = np.bincount(key, minlength=npf * 102 * K * 2)
    idx = np.nonzero(n)[0]; Ab = idx % 2; kb = (idx // 2) % K; ps = idx // (2 * K); sb = ps % 102; pb = ps // 102
    return dict(k=kb.astype(float), A=Ab.astype(bool), p=pshare[pb, sb], pref=pb, n=n[idx].astype(float),
                key=idx, cellkey=key.reshape(len(sel), 102), cell=sel, npref=npf)


def ll(rho, k, A, p):
    p = np.clip(p, 1e-9, 1 - 1e-9)
    if rho <= 1e-12: lp = k * np.log1p(-p)
    else:
        a = p * (1 - rho) / rho; b = (1 - p) * (1 - rho) / rho
        lp = betaln(a, b + k) - betaln(a, b)
    lp = np.minimum(lp, -1e-15)
    return np.where(A, lp, np.log(-np.expm1(lp)))


def fit_rho(T, m):
    f = lambda r: -(T['n'][m] * ll(r, T['k'][m], T['A'][m], T['p'][m])).sum()
    return float(minimize_scalar(f, bounds=(1e-6, 0.5), method='bounded', options=dict(xatol=1e-7)).x)


def h3(F, ptr, ind, clus, cellpref=True):
    T = h3_table(F, ptr, ind, cellpref=cellpref); npref = T['npref']
    rho_full = fit_rho(T, np.ones(len(T['n']), bool))
    seeds = np.random.default_rng(SEED).integers(0, 2**31, NS); rhos, ds = [], []
    for i, sd in enumerate(seeds):
        rng = np.random.default_rng(sd); half = rng.permutation(npref)[:npref // 2]
        tr = np.isin(T['pref'], half); te = ~tr; rho = fit_rho(T, tr)
        d = ll(rho, T['k'], T['A'], T['p']) - ll(0, T['k'], T['A'], T['p'])
        rhos.append(rho); ds.append(float((T['n'][te] * d[te]).sum() / T['n'][te].sum()))
        if i == 0:  # cluster bootstrap (SAP: interval by bootstrap) on split 1's test half
            dfull = np.zeros(T['key'].max() + 1); dfull[T['key']] = d
            tefull = np.zeros(T['key'].max() + 1, bool); tefull[T['key']] = te
            ct = tefull[T['cellkey'][:, 0]]  # a cell's prefecture fixes its half
            dcell = dfull[T['cellkey'][ct]].sum(1); ncell = np.full(ct.sum(), 102.0)
            cl = clus[T['cell'][ct]]; u, inv = np.unique(cl, return_inverse=True)
            su = np.bincount(inv, dcell, len(u)); cn = np.bincount(inv, ncell, len(u))
            r2 = np.random.default_rng(SEED); bs = []
            for b in range(NB):
                c = np.bincount(r2.integers(0, len(u), len(u)), minlength=len(u)); bs.append((su * c).sum() / (cn * c).sum())
            split1 = float(su.sum() / cn.sum())
        log(f'  splits {i + 1}/{NS}')
    byk = []
    for kk in range(2, 21):
        m = T['k'] == kk
        if not m.any(): continue
        nn = T['n'][m]; Pbb = np.exp(ll(rho_full, T['k'][m], np.ones(m.sum(), bool), T['p'][m]))
        Pin = (1 - T['p'][m]) ** kk
        byk.append(dict(k=kk, obs=float((nn * T['A'][m]).sum() / nn.sum()), ind=float((nn * Pin).sum() / nn.sum()),
                        bb=float((nn * Pbb).sum() / nn.sum()), n=int(nn.sum())))
    return dict(rho_full=rho_full, rho_split_range=[float(min(rhos)), float(max(rhos))],
                oos_mean=float(np.mean(ds)), oos_split_pct=[float(np.percentile(ds, 0.5)), float(np.percentile(ds, 99.5))],
                oos_boot_split1=split1, oos_boot_ci=[float(np.percentile(bs, 0.5)), float(np.percentile(bs, 99.5))], byk=byk)


def keff(h3res, F):
    Ow = F['O'].reshape(len(F['O']), -1)[:, WIN]; p = float(Ow.mean()); q = 1 - p; rho = h3res['rho_full']
    a = p * (1 - rho) / rho; b = q * (1 - rho) / rho
    model = {kk: float((betaln(a, b + kk) - betaln(a, b)) / np.log(q)) for kk in (2, 5, 10, 20, 50, 100, 1000)}
    obs = {r['k']: float(np.log(r['obs']) / np.log(q)) for r in h3res['byk'] if r['k'] in (2, 5, 10, 20)}
    return dict(p_open_W=p, keff_model=model, keff_obs=obs, limit_note='k_eff grows without bound but only logarithmically in k for rho > 0 (D-08)')


# ------------------------------------------------------------------ tasks
def T_inputs():
    F = facilities(); Fall = facilities(dept='.')  # any department: for cell clusters and completeness
    return dict(n_listed_im=int(F['n_listed']), n_any_slot=int(F['n_any_slot']), n_final=int(F['n_final']),
                excluded=int(F['n_listed'] - F['n_final']), n_facility_file=int(F['n_facility_file']),
                n_any_dept_with_hours=int(Fall['n_final']), cells=int(len(mesh()['pop'])), pop=float(mesh()['pop'].sum()))


def T_primary():
    F = facilities(); clus = cell_cluster(facilities(dept='.'))
    out, slot, k, cov = summary(F, boot=True, clus=clus)
    w = mesh()['pop']; st = k > 0; Gc = 1 - slot[:, WIN].mean(1); tot = w.sum()
    lab = lambda s: f"{['Mon','Tue','Wed','Thu','Fri','Sat','Sun'][s // 48]} {s % 48 // 2:02d}:{30 * (s % 2):02d}"
    out.update(cov_curve=[float(x) for x in cov], thu_pm=float(cov[THU].mean()), oth_pm=float(cov[OTH].mean()),
               min_wd_day=dict(slot=lab(min(tc.sl(0, 9, 17.5) + tc.sl(1, 9, 17.5) + tc.sl(2, 9, 17.5) + tc.sl(3, 9, 17.5) + tc.sl(4, 9, 17.5), key=lambda s: cov[s])),
                               value=float(min(cov[s] for d in range(5) for s in tc.sl(d, 9, 17.5)))),
               at_1300={lab(d * 48 + 26): float(cov[d * 48 + 26]) for d in range(7)},
               pop_no_static_M=float(w[~st].sum() / 1e6), share_static_no_gap=float(w[st & (Gc == 0)].sum() / w[st].sum() * 100),
               share_total_no_gap=float(w[st & (Gc == 0)].sum() / tot * 100),
               gap_ge25_M=float(w[st & (Gc >= .25)].sum() / 1e6), gap_ge25_pct=float(w[st & (Gc >= .25)].sum() / tot * 100),
               gap_ge50_M=float(w[st & (Gc >= .5)].sum() / 1e6), gap_ge50_pct=float(w[st & (Gc >= .5)].sum() / tot * 100),
               H1_people_M=float(out['H1'] / 100 * tot / 1e6),
               pop_share_k_gt20=float(w[k > 20].sum() / tot * 100), allclosed_W_k_gt20=float((w[k > 20] * Gc[k > 20]).sum() / w[k > 20].sum() * 100))
    t3 = pd.qcut(w, 3, labels=False, duplicates='drop')
    out['static_by_all_tertile'] = [float(w[(t3 == t) & st].sum() / w[t3 == t].sum() * 100) for t in range(3)]
    np.savez_compressed(f"{ROOT}/primary_state.npz", slot=slot, k=k)
    return out


def T_h2():
    F = facilities(); ptr, ind = neighbours(F, R4, 'prim')
    return synchrony(F, ptr, ind, F['pref'])


def T_h3():
    F = facilities(); ptr, ind = neighbours(F, R4, 'prim'); clus = cell_cluster(facilities(dept='.'))
    r = h3(F, ptr, ind, clus); r['keff'] = keff(r, F); return r


def T_h5_2024():
    F = facilities('20241201'); clus = cell_cluster(facilities(dept='.'))
    out, *_ = summary(F, tag='s2024', boot=True, clus=clus); ptr, ind = neighbours(F, R4, 's2024')
    out['H2'] = synchrony(F, ptr, ind, F['pref'])
    r = h3(F, ptr, ind, clus); out['H3'] = {k: r[k] for k in ('rho_full', 'oos_mean', 'oos_split_pct', 'oos_boot_ci')}
    out['clinics'] = int(F['n_final']); return out


def T_snapshots():
    out = {}
    for d in ('20250601', '20251201'):
        F = facilities(d); s, *_ = summary(F, tag=f's{d}'); s['clinics'] = int(F['n_final']); out[d] = s; log('  snapshot', d)
    return out


def T_sens():
    m = mesh(); F = facilities(); out = {}
    for r in (2.0, 8.0):
        out[f'r{r}'], *_ = summary(F, r=r)
    # S1 nth-week closures as expected open share (weight 1 - share of weeks closed)
    Oe = F['O'].astype(float) * (1 - F['nth'][:, :, None])
    ptr, ind = neighbours(F, R4, 'prim'); w = m['pop']; k = np.diff(ptr)
    # expected all-closed per cell-slot: product over neighbours of (1 - Oe) ; computed in chunks
    flat = Oe.reshape(len(Oe), -1).astype(np.float32); logc = np.log(np.clip(1 - flat, 1e-12, 1)).astype(np.float32)
    slotE = np.zeros((len(k), 336), np.float32)
    for a in range(0, len(k), 5000):
        b = min(len(k), a + 5000); p0, p1 = ptr[a], ptr[b]
        if p1 == p0: continue
        kk = k[a:b]; nz = kk > 0
        cs = np.add.reduceat(logc[ind[p0:p1]], ptr[a:b][nz] - p0, axis=0); slotE[a:b][nz] = 1 - np.exp(cs)
    parts = h1h4_parts(slotE, k > 0, w); h1, h4 = h1h4_from({kk: v.sum() for kk, v in parts.items()})
    out['S1_nth_week'] = dict(H1=float(h1), H4=float(h4))
    out['elderly65'], *_ = summary(F, w=m['p65'])
    Fp = facilities(dept='小児科'); out['paediatric_0_14'], *_ = summary(Fp, tag='paed', w=m['p014']); out['paediatric_0_14']['clinics'] = int(Fp['n_final'])
    Fh = facilities(hospitals=True); Fs2 = merge(F, Fh); out['S2_hospitals_added'], *_ = summary(Fs2, tag='s2hosp'); out['S2_hospitals_added']['hospitals'] = int(Fh['n_final'])
    Fr = facilities(kind='外来受付'); out['S4_reception'], *_ = summary(Fr, tag='s4rec'); out['S4_reception']['clinics'] = int(Fr['n_final'])
    Fx = facilities(dept='内科', exact=True); out['E1_GIM_only'], *_ = summary(Fx, tag='gim'); out['E1_GIM_only']['clinics'] = int(Fx['n_final'])
    return out


def T_currency():
    ids = {}; mats = {}
    for d in ('20241201', '20250601', '20251201', '20260601'):
        F = facilities(d); ids[d] = F['ids']; mats[d] = dict(zip(F['ids'], F['O'].reshape(len(F['O']), -1)))
    common = set.intersection(*[set(v) for v in ids.values()])
    same = sum(all((mats[d][i] == mats['20260601'][i]).all() for d in mats) for i in common)
    return dict(per_snapshot={d: int(len(v)) for d, v in ids.items()}, in_all_four=len(common), unchanged_all_four=int(same),
                unchanged_pct=float(same / len(common) * 100))


def T_holiday():
    F = facilities(); ptr, ind = neighbours(F, R4, 'prim'); w = mesh()['pop']
    acc = unpack(or_reduce(pack(F['H']), ptr, ind), 48); cov = (w[:, None] * acc).sum(0) / w.sum() * 100
    return dict(hol_10=float(cov[20]), hol_15=float(cov[30]), clinics_open_any_holiday=int(F['H'].any(1).sum()))


def T_explore():
    F = facilities(); ptr, ind = neighbours(F, R4, 'prim'); w = mesh()['pop']; out = {}
    out['E2_within_municipality'] = synchrony(F, ptr, ind, F['muni'], nperm=200)
    # E3 rho by k band (and k > 20)
    T = h3_table(F, ptr, ind, kmax=50)
    out['E3_rho_by_k'] = {f'{a}-{b}': fit_rho(T, (T['k'] >= a) & (T['k'] <= b)) for a, b in ((2, 4), (5, 8), (9, 20), (21, 50))}
    # E4 H4 within k strata
    z = np.load(f"{ROOT}/primary_state.npz"); slot, k = z['slot'], z['k']; Gc = 1 - slot[:, WIN].mean(1)
    e4 = {}
    for a, b in ((1, 1), (2, 4), (5, 10**9)):
        m = (k >= a) & (k <= b); t = pd.qcut(w[m], 3, labels=False, duplicates='drop')
        g = lambda tt: float(np.average(Gc[m][t == tt], weights=w[m][t == tt]) * 100)
        e4[f'k{a}-{b if b < 10**9 else "inf"}'] = dict(lo=g(0), hi=g(2), diff=g(0) - g(2), pop_M=float(w[m].sum() / 1e6))
    out['E4_H4_by_k'] = e4
    # E5 staggering: clinics closed all Thursday 14-17:30 but open some other weekday afternoon -> move the closed half day
    O = F['O'].copy().reshape(len(F['O']), 7, 48); pm = np.arange(28, 35)
    thu_closed = ~O[:, 3, pm].any(1); other_open = np.array([O[:, d, pm].all(1) for d in (0, 1, 2, 4)]).T
    cand = np.where(thu_closed & other_open.all(1))[0]
    base, *_ = summary(F); res = []
    rng = np.random.default_rng(SEED)
    for it in range(20):
        O2 = O.copy(); days = rng.choice([0, 1, 2, 4], len(cand))
        for d in (0, 1, 2, 4):
            sel = cand[days == d]; O2[np.ix_(sel, [d], pm)] = False
        # also restore the 3 non-afternoon flags properly: set Thursday afternoon open for candidates
        for i in cand: O2[i, 3, pm] = True
        s, slot2, _, cov2 = summary(F, O=O2)
        res.append(dict(H1=s['H1'], meanG_W=s['meanG_W'], thu_pm=float(cov2[THU].mean()), oth_pm=float(cov2[OTH].mean()),
                        wd_pm_min=float(min(cov2[d * 48 + s] for d in range(5) for s in pm))))
        log(f'  stagger {it + 1}/20')
    out['E5_stagger'] = dict(clinics_moved=int(len(cand)), base=dict(H1=base['H1'], meanG_W=base['meanG_W']),
                             draws_mean={kk: float(np.mean([r[kk] for r in res])) for kk in res[0]},
                             draws_range={kk: [float(min(r[kk] for r in res)), float(max(r[kk] for r in res))] for kk in res[0]})
    return out


TASKS = dict(inputs=T_inputs, primary=T_primary, h2=T_h2, h3=T_h3, sens=T_sens, h5_2024=T_h5_2024,
             snapshots=T_snapshots, currency=T_currency, holiday=T_holiday, explore=T_explore)


def T_added():
    m = mesh(); F = facilities(); w = m['pop']; out = {}
    Fs = facilities(strict=True); out['S5_strict'], *_ = summary(Fs, tag='s5'); out['S5_strict']['clinics'] = int(Fs['n_final'])
    Fha = facilities(dept='.', hospitals=True); out['S2_all_hospital_depts'], *_ = summary(merge(F, Fha), tag='s2all')
    out['S2_all_hospital_depts']['hospitals'] = int(Fha['n_final'])
    # psychosomatic-only matches
    hrs = tc.readzip(f"{tc.R}/navii/02-2_clinic_speciality_hours_20260601.zip")
    h = hrs[hrs['診療科目名'].str.contains('内科', na=False)]
    only = h.groupby('ID')['診療科目名'].apply(lambda x: set(x) <= {'心療内科'})
    out['psychosomatic_only_clinics'] = int(only.sum()); out['psychosomatic_only_in_primary'] = int(np.isin(F['ids'], only[only].index).sum())
    # descriptives behind text numbers
    z = np.load(f"{ROOT}/primary_state.npz"); slot, k = z['slot'], z['k']; Gc = 1 - slot[:, WIN].mean(1); st = k > 0
    g25 = st & (Gc >= .25)
    out['gap25_share_k1_20'] = float(w[g25 & (k <= 20)].sum() / w[g25].sum() * 100)
    out['pop_share_k1_20'] = float(w[(k >= 1) & (k <= 20)].sum() / w.sum() * 100)
    out['mean_gap_k1_20'] = float(np.average(Gc[(k >= 1) & (k <= 20)], weights=w[(k >= 1) & (k <= 20)]) * 100)
    out['mean_gap_k_gt20'] = float(np.average(Gc[k > 20], weights=w[k > 20]) * 100)
    idx = np.where(st)[0]; t = pd.qcut(w[idx], 3, labels=False, duplicates='drop')
    out['H4_tertiles'] = [dict(pop_M=float(w[idx][t == i].sum() / 1e6), cells=int((t == i).sum()),
                               median_k_popweighted=float(k[idx][t == i][np.argsort(k[idx][t == i])][np.searchsorted(np.cumsum(w[idx][t == i][np.argsort(k[idx][t == i])]), w[idx][t == i].sum() / 2)]),
                               gap=float(np.average(Gc[idx][t == i], weights=w[idx][t == i]) * 100)) for i in range(3)]
    d = pd.qcut(w[idx], 10, labels=False, duplicates='drop')
    out['deciles'] = [dict(decile=int(i + 1), gap=float(np.average(Gc[idx][d == i], weights=w[idx][d == i]) * 100),
                           median_residents=float(np.median(w[idx][d == i]))) for i in range(int(d.max()) + 1)]
    # equivalent independent clinics against slot-specific independence (secondary)
    h3r = load('h3'); byk = pd.DataFrame(h3r['byk']); li = np.log(byk.ind.values); kk = byk.k.values
    def kprime(o):
        lo = np.log(o)
        if lo > li[0]: return float(kk[0] + (lo - li[0]) / (li[1] - li[0]) * (kk[1] - kk[0]))
        return float(np.interp(-lo, -li, kk))
    out['kprime_slot_independence'] = {int(a): kprime(o) for a, o in zip(kk, byk.obs) if a in (2, 5, 10, 20)}
    q = 1 - load('h3')['keff']['p_open_W']
    out['keff_slot_independence_only'] = {int(a): float(np.log(i) / np.log(q)) for a, i in zip(kk, byk.ind) if a in (2, 20)}
    return out

TASKS['added'] = T_added


def ols_hc3(y, X):
    """OLS with HC3 standard errors. X without intercept; returns coef, se, 95% CI for each column."""
    from scipy import stats
    Xc = np.column_stack([np.ones(len(y)), X]); n, kx = Xc.shape
    XtX = np.linalg.inv(Xc.T @ Xc); b = XtX @ Xc.T @ y; e = y - Xc @ b
    h = np.einsum('ij,jk,ik->i', Xc, XtX, Xc); w = (e / (1 - h)) ** 2
    V = XtX @ (Xc.T * w) @ Xc @ XtX; se = np.sqrt(np.diag(V)); t = stats.t.ppf(0.975, n - kx)
    pv = 2 * stats.t.sf(np.abs(b / se), n - kx)
    return [dict(b=float(b[i]), se=float(se[i]), lo=float(b[i] - t * se[i]), hi=float(b[i] + t * se[i]), p=float(pv[i])) for i in range(kx)]


def ndb_outofhours():
    """Y1: NDB 11th (FY2024, with public-expense receipts) prefecture counts of out-of-hours, holiday,
    late-night (incl. special out-of-hours and the infant/paediatric versions) add-ons to first-visit,
    revisit and outpatient-care fees, outpatient only (D-07)."""
    d = pd.read_excel(f"{tc.R}/outcome/ndb/shosai_pref.xlsx", sheet_name='外来（加算）', header=None)
    hdr = [str(v) for v in d.iloc[2]]; c0 = hdr.index('01')  # first prefecture column
    name = d.iloc[:, c0 - 4].astype(str)                       # 診療行為 (name) column
    sel = name.str.contains('時間外加算|休日加算|深夜加算|夜間加算|時間外特例医療機関加算') & ~name.str.contains('対応加算|夜間・早朝|（入院）')
    cols = list(range(c0, c0 + 47)); codes = [str(c).zfill(2) for c in d.iloc[2, cols]]
    assert codes[0] == '01' and codes[-1] == '47', codes
    tot = pd.to_numeric(d.loc[sel, c0 - 1], errors='coerce')
    raw = d.loc[sel, cols]
    nonnum = sorted({str(v) for v in raw.values.ravel() if pd.isna(pd.to_numeric(v, errors='coerce'))})
    assert set(nonnum) <= {'-', '‐', '－', 'nan', ''}, nonnum  # only suppression marks (<10) may be non-numeric
    vals = raw.apply(lambda c: pd.to_numeric(c, errors='coerce')).fillna(0).astype(float)
    assert (vals.sum(1) <= tot + 1e-6).all() and (vals.sum(1) >= 0.999 * tot - 50).all(), 'prefecture sums do not match totals'
    return dict(zip(codes, vals.sum(0).values.astype(float))), list(name[sel])


def T_outcome():
    from scipy.stats import spearmanr
    m = mesh(); w = m['pop']; z = np.load(f"{ROOT}/primary_state.npz"); slot, k = z['slot'], z['k']
    cpref = np.array([c[:2] for c in cell_cluster(facilities(dept='.'))])
    ev = np.array(sum([tc.sl(d, 18, 21) for d in range(5)], []))
    g1 = 1 - slot[:, WIN].mean(1); g2 = 1 - slot[:, ev].mean(1)  # cells without static access: all slots closed -> 1
    prefs = sorted(set(cpref)); rows = []
    for pcode in prefs:
        mm = cpref == pcode; ww = w[mm]
        rows.append(dict(pref=pcode, pop=float(ww.sum()), X1=float(np.average(g1[mm], weights=ww) * 100),
                         X2=float(np.average(g2[mm], weights=ww) * 100), age65=float(m['p65'][mm].sum() / ww.sum() * 100),
                         logdens=float(np.log(np.average(ww, weights=ww)))))
    D = pd.DataFrame(rows).set_index('pref')
    y1, names = ndb_outofhours(); D['Y1'] = pd.Series(y1) / D['pop'] * 1000
    zs = lambda v: (v - v.mean()) / v.std(ddof=1)
    res = {}
    for hname, x, y in (('H6_X1_Y1', 'X1', 'Y1'), ('H7_X2_Y1', 'X2', 'Y1')):
        dd = D.dropna(subset=[x, y]); coef = ols_hc3(zs(dd[y]).values, np.column_stack([zs(dd[x]), zs(dd['age65']), zs(dd['logdens'])]))
        rho, pr = spearmanr(dd[x], dd[y])
        res[hname] = dict(n=int(len(dd)), beta_std=coef[1], age65=coef[2], logdens=coef[3], spearman=float(rho), spearman_p=float(pr))
    ps = sorted([(res[h]['beta_std']['p'], h) for h in res]); mtests = 3  # Holm over the 3 planned tests (H8 counted)
    run = 0.0
    for j, (pv, h) in enumerate(ps):
        run = max(run, min(1.0, (mtests - j) * pv)); res[h]['p_holm'] = float(run)
    res['H8_X1_Y2'] = 'not run: FDMA file not reachable from this environment'
    # missing clinics
    cnt = json.load(open(f"{tc.R}/outcome/mhlw/clinics_by_pref_202605.json"))
    fac = tc.readzip(f"{tc.R}/navii/02-1_clinic_facility_info_20260601.zip").drop_duplicates('ID')
    nf = fac['都道府県コード'].astype(str).str.zfill(2).value_counts()
    D['coverage'] = [nf.get(pc, 0) / cnt[pc]['clinics'] * 100 for pc in D.index]
    rho, pr = spearmanr(D['coverage'], D['X1'])
    hi = D.index[D['coverage'] >= D['coverage'].median()]; mm = np.isin(cpref, hi)
    parts = h1h4_parts(slot[mm], (k > 0)[mm], w[mm]); h1, h4 = h1h4_from({kk: v.sum() for kk, v in parts.items()})
    res['missing'] = dict(coverage_min=float(D['coverage'].min()), coverage_max=float(D['coverage'].max()),
                          coverage_median=float(D['coverage'].median()), spearman_cov_X1=float(rho), p=float(pr),
                          prefs_hi=int(len(hi)), H1_hi=float(h1), H4_hi=float(h4))
    res['addon_items'] = names; res['table'] = D.reset_index().to_dict('records')
    res['Y1_national_per1000'] = float(sum(y1.values()) / D['pop'].sum() * 1000)
    return res

TASKS['outcome'] = T_outcome


def T_verify():
    """Numerical check of B(a, b+k)/B(a, b) against its product form, the rho -> 0 limit, a simulation
    check, and the large-k behaviour of k_eff (D-08)."""
    rng = np.random.default_rng(SEED); err = 0.0
    for _ in range(1000):
        pp = rng.uniform(.02, .98); rr = rng.uniform(.001, .9); a = pp * (1 - rr) / rr; b = (1 - pp) * (1 - rr) / rr
        for kk in range(1, 31):
            err = max(err, abs(np.exp(betaln(a, b + kk) - betaln(a, b)) - np.prod([(b + i) / (a + b + i) for i in range(kk)])))
    h3r = load('h3'); pp, rr = h3r['keff']['p_open_W'], h3r['rho_full']; a = pp * (1 - rr) / rr; b = (1 - pp) * (1 - rr) / rr
    P = rng.beta(a, b, 400000); sim = {}
    for kk in (2, 5, 10, 20):
        sim[kk] = dict(simulated=float((rng.binomial(kk, P) == 0).mean()), formula=float(np.exp(betaln(a, b + kk) - betaln(a, b))))
    q = 1 - pp
    keff = {kk: float((betaln(a, b + kk) - betaln(a, b)) / np.log(q)) for kk in (10, 100, 1000, 10000, 100000)}
    return dict(identity_max_abs_error=float(err), sim=sim, keff_large_k=keff, alpha=float(a), p=float(pp), rho=float(rr),
                note='P(all closed) ~ C k^-alpha, so k_eff grows like alpha*log(k)/(-log q): unbounded but logarithmic')

TASKS['verify'] = T_verify


def T_final_desc():
    """Descriptive values quoted in the text that no other task stores."""
    p = load('primary'); cov = np.array(p['cov_curve']); pm = range(28, 35)
    lab = lambda d, s: f"{['Mon','Tue','Wed','Thu','Fri','Sat','Sun'][d]} {s // 2:02d}:{30 * (s % 2):02d}"
    d0, s0 = min(((d, s) for d in range(5) for s in pm), key=lambda t: cov[t[0] * 48 + t[1]])
    return dict(lowest_weekday_afternoon_slot=lab(d0, s0), lowest_weekday_afternoon_cov=float(cov[d0 * 48 + s0]),
                sun_15=float(cov[6 * 48 + 30]), sat_15=float(cov[5 * 48 + 30]), mon_10=float(cov[20]), mon_19=float(cov[38]),
                h3_table_cells=None)

TASKS['final_desc'] = T_final_desc


def ols_cluster(y, X, groups, fe=True):
    """OLS with optional group fixed effects; CR1 cluster-robust SE by group; t on G-1 df.
    Returns coef/se/CI/p for the columns of X (FE and intercept not reported)."""
    from scipy import stats
    g = pd.factorize(groups)[0]; G = g.max() + 1
    D = np.eye(G)[g][:, 1:] if fe else np.zeros((len(y), 0))
    Xc = np.column_stack([np.ones(len(y)), X, D]); n, kx = Xc.shape
    XtX = np.linalg.pinv(Xc.T @ Xc); b = XtX @ Xc.T @ y; e = y - Xc @ b
    meat = np.zeros((kx, kx))
    for j in range(G):
        sj = Xc[g == j].T @ e[g == j]; meat += np.outer(sj, sj)
    c = G / (G - 1) * (n - 1) / (n - kx); V = c * XtX @ meat @ XtX; se = np.sqrt(np.diag(V))
    t = stats.t.ppf(0.975, G - 1); out = []
    for i in range(1, 1 + X.shape[1]):
        out.append(dict(b=float(b[i]), se=float(se[i]), lo=float(b[i] - t * se[i]), hi=float(b[i] + t * se[i]),
                        p=float(2 * stats.t.sf(abs(b[i] / se[i]), G - 1))))
    return out


def ndb_area():
    """Y1 at secondary-medical-area level (D-10): same 33 items as D-07, NDB 11th, by area of the treating facility."""
    d = pd.read_excel(f"{tc.R}/outcome/area/shosai_area.xlsx", sheet_name='外来（加算）', header=None)
    hdr = [str(v) for v in d.iloc[3]]; c0 = [i for i, v in enumerate(hdr) if v.startswith('01')][0]
    name = d.iloc[:, c0 - 4].astype(str)
    sel = name.str.contains('時間外加算|休日加算|深夜加算|夜間加算|時間外特例医療機関加算') & ~name.str.contains('対応加算|夜間・早朝|（入院）')
    codes = [str(v) for v in d.iloc[4]]; cols = [i for i in range(c0, d.shape[1]) if re.fullmatch(r'\d{4}', codes[i].strip())]
    raw = d.loc[sel, cols]
    nonnum = sorted({str(v) for v in raw.values.ravel() if pd.isna(pd.to_numeric(v, errors='coerce'))})
    assert set(nonnum) <= {'-', '‐', '－', 'nan', ''}, nonnum
    vals = raw.apply(lambda c: pd.to_numeric(c, errors='coerce')).fillna(0).astype(float)
    return dict(zip([codes[i].strip() for i in cols], vals.sum(0).values)), int(sel.sum())


def T_area():
    from scipy.stats import spearmanr
    m = mesh(); w = m['pop']; z = np.load(f"{ROOT}/primary_state.npz"); slot = z['slot']
    cm = cell_cluster(facilities(dept='.'))
    mp = {r['muni']: r['area'] for r in json.load(open(f"{tc.R}/outcome/area/muni_area_r6.json"))}
    carea = np.array([mp[c] for c in cm])
    ev = np.array(sum([tc.sl(d, 18, 21) for d in range(5)], []))
    g1 = 1 - slot[:, WIN].mean(1); g2 = 1 - slot[:, ev].mean(1)
    df = pd.DataFrame(dict(area=carea, w=w, g1w=g1 * w, g2w=g2 * w, a65=m['p65'], ww=w * w))
    A = df.groupby('area').sum()
    A['X1'] = A.g1w / A.w * 100; A['X2'] = A.g2w / A.w * 100; A['age65'] = A.a65 / A.w * 100; A['logdens'] = np.log(A.ww / A.w)
    y_old, nitems = ndb_area()
    # D-11: NDB areas follow pre-2024 definitions in some prefectures (Akita); map each NDB area to the 2024 area
    # containing all of its municipalities (April 2021 correspondence table for the old codes).
    old = json.load(open(f"{tc.R}/outcome/area/muni_area_r3.json")); o2m = {}
    for r in old: o2m.setdefault(r['area'], set()).add(r['muni'])
    remap = {}
    for code in y_old:
        tg = {mp.get(mu) for mu in o2m.get(code, set())} - {None}
        assert len(tg) <= 1, (code, tg); remap[code] = tg.pop() if tg else code
    y = {}
    for code, val in y_old.items(): y[remap[code]] = y.get(remap[code], 0) + val
    changed = {k: v for k, v in remap.items() if k != v}
    A['Y1'] = pd.Series(y) / A.w * 1000
    Fh = facilities(dept='.', hospitals=True); harea = pd.Series([mp.get(c) for c in Fh['muni']]).value_counts()
    A['hosp100k'] = harea.reindex(A.index).fillna(0) / A.w * 1e5
    A['pref'] = [a[:2] for a in A.index]
    A = A[A.w > 0].dropna(subset=['Y1'])
    zs = lambda v: ((v - v.mean()) / v.std(ddof=1)).values
    res = dict(n_areas=int(len(A)), n_items=nitems, areas_in_ndb=len(y_old), areas_after_remap=len(y), remapped=changed,
               areas_missing_in_ndb=sorted(set(A.index) - set(y))[:10], ndb_areas_unused=sorted(set(y) - set(A.index))[:10])
    for h, x in (('H9_X1', 'X1'), ('H10_X2', 'X2')):
        X = np.column_stack([zs(A[x]), zs(A.age65), zs(A.logdens)])
        prim = ols_cluster(zs(A.Y1), X, A.pref.values, fe=True)
        nofe = ols_hc3(zs(A.Y1), X)
        Xh = np.column_stack([X, zs(A.hosp100k)]); hos = ols_cluster(zs(A.Y1), Xh, A.pref.values, fe=True)
        rho, pr = spearmanr(A[x], A.Y1)
        res[h] = dict(primary_fe=prim[0], covariates_fe=dict(age65=prim[1], logdens=prim[2]), no_fe_hc3=nofe[1],
                      with_hospitals_fe=hos[0], hospitals_coef=hos[3], spearman=float(rho), spearman_p=float(pr))
    ps = sorted([(res[h]['primary_fe']['p'], h) for h in ('H9_X1', 'H10_X2')]); run = 0.0
    for j, (pv, h) in enumerate(ps):
        run = max(run, min(1.0, (2 - j) * pv)); res[h]['p_holm'] = float(run)
    res['Y1_summary'] = dict(mean=float(A.Y1.mean()), sd=float(A.Y1.std()), min=float(A.Y1.min()), max=float(A.Y1.max()))
    res['X_summary'] = dict(X1_mean=float(A.X1.mean()), X1_sd=float(A.X1.std()), X2_mean=float(A.X2.mean()), X2_sd=float(A.X2.std()))
    res['table'] = A[['w', 'X1', 'X2', 'age65', 'logdens', 'Y1', 'hosp100k', 'pref']].reset_index().to_dict('records')
    return res

TASKS['area'] = T_area

if __name__ == '__main__':
    todo = sys.argv[1:] or list(TASKS)
    for i, t in enumerate(todo, 1):
        if done(t): log(f'[{i}/{len(todo)}] {t}: cached, skip'); continue
        log(f'[{i}/{len(todo)}] {t}: start'); save(t, TASKS[t]())
