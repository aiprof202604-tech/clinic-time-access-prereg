"""Core builders for 261212TA (resumable via npz caches). Import and call load_all()."""
import numpy as np, pandas as pd, zipfile, io, glob, re, os
from scipy.spatial import cKDTree
ROOT = "/home/claude/ta"; R = f"{ROOT}/raw"
DAYS = ['月', '火', '水', '木', '金', '土', '日']

def readzip(p):
    z = zipfile.ZipFile(p); n = [x for x in z.namelist() if x.lower().endswith('.csv')][0]
    return pd.read_csv(io.BytesIO(z.read(n)), dtype=str, encoding='utf-8-sig')

def tmin(s):
    if not isinstance(s, str): return None
    m = re.fullmatch(r'(\d{1,2}):(\d{2})', s.strip())
    return int(m.group(1)) * 60 + int(m.group(2)) if m else None

def build_open(hrs, dept_regex, strict=False):
    h = hrs[hrs['診療科目名'].str.contains(dept_regex, na=False, regex=True)]
    ids = h.ID.unique(); idx = {k: i for i, k in enumerate(ids)}
    O = np.zeros((len(ids), 7, 48), bool)
    for d, day in enumerate(DAYS):
        st = h[f'{day}_診療開始時間'].map(tmin); en = h[f'{day}_診療終了時間'].map(tmin)
        for i, a, b in zip(h.ID.map(idx).values, st.values, en.values):
            if a is None or b is None or pd.isna(a) or pd.isna(b): continue
            a = int(a); b = int(b)
            if strict and (a == b or (b - a) % 1440 >= 720): continue
            if b <= a: b += 1440
            for s in range(48):
                s0 = s * 30; s1 = s0 + 30
                if a <= s0 and b >= s1: O[i, d, s] = True
                if b > 1440 and s1 <= b - 1440 and a <= 1440: O[i, (d + 1) % 7, s] = True
    return ids, O

R_EARTH = 6371.0088  # km, mean earth radius


def km(lat, lon):
    """3-D Cartesian coordinates (km) on the sphere. Euclidean (chord) distance between these points is a
    monotone function of great-circle distance; use chord(r) as the query radius for great-circle distance r."""
    la = np.deg2rad(np.asarray(lat, float)); lo = np.deg2rad(np.asarray(lon, float))
    return np.c_[R_EARTH * np.cos(la) * np.cos(lo), R_EARTH * np.cos(la) * np.sin(lo), R_EARTH * np.sin(la)]


def chord(r):
    """Chord length (km) for great-circle distance r (km)."""
    return 2 * R_EARTH * np.sin(r / (2 * R_EARTH))

def mesh_table(cols=('T001142001', 'T001142004', 'T001142019')):
    rows = []
    for p in sorted(glob.glob(f'{R}/mesh/T001142_*.zip')):
        z = zipfile.ZipFile(p)
        t = pd.read_csv(io.BytesIO(z.read(z.namelist()[0])), dtype=str, encoding='cp932', skiprows=[1], usecols=['KEY_CODE', *cols])
        rows.append(t)
    M = pd.concat(rows, ignore_index=True)
    for c in cols: M[c] = pd.to_numeric(M[c].str.replace('*', '', regex=False), errors='coerce').fillna(0)
    M = M[M['T001142001'] > 0].reset_index(drop=True)
    k = M.KEY_CODE.astype(str)
    lat = k.str[:2].astype(int) / 1.5 + k.str[4].astype(int) * 5 / 60 + k.str[6].astype(int) * 30 / 3600
    lon = k.str[2:4].astype(int) + 100 + k.str[5].astype(int) * 7.5 / 60 + k.str[7].astype(int) * 45 / 3600
    q = k.str[8].astype(int)
    M['lat'] = lat + np.where(q.isin([3, 4]), 15 / 3600, 0) + 7.5 / 3600
    M['lon'] = lon + np.where(q.isin([2, 4]), 22.5 / 3600, 0) + 11.25 / 3600
    return M

def load_snapshot(date='20260601', dept='内科', strict=False):
    cache = f'{ROOT}/cache_{date}_{dept}{"_strict" if strict else ""}.npz'
    fac = readzip(f'{R}/navii/02-1_clinic_facility_info_{date}.zip').drop_duplicates('ID').set_index('ID')
    if os.path.exists(cache):
        z = np.load(cache, allow_pickle=True); ids, O = z['ids'], z['O']
    else:
        hrs = readzip(f'{R}/navii/02-2_clinic_speciality_hours_{date}.zip')
        ids, O = build_open(hrs, dept, strict); np.savez_compressed(cache, ids=ids, O=O)
    keep = O.any((1, 2)); ids, O = ids[keep], O[keep]
    f = fac.loc[ids]
    C = np.c_[pd.to_numeric(f['所在地座標（緯度）'], errors='coerce'), pd.to_numeric(f['所在地座標（経度）'], errors='coerce')]
    ok = ~np.isnan(C).any(1)
    return dict(fac=fac, ids=ids[ok], O=O[ok], C=C[ok], pref=f['都道府県コード'].values[ok])

def slots(nb, O):
    flat = O.reshape(len(O), -1); s = np.zeros((len(nb), 336), bool)
    for i, x in enumerate(nb):
        if x: s[i] = flat[x].any(0)
    return s

def sl(day, h0, h1): return [day * 48 + s for s in range(int(h0 * 2), int(h1 * 2))]
THU = sl(3, 14, 17.5); OTH = sum([sl(d, 14, 17.5) for d in [0, 1, 2, 4]], [])
WIN = sum([sl(d, 9, 17.5) for d in range(6)], [])

def summary(slot, static, w):
    covs = (w * static).sum() / w.sum(); cov = (w[:, None] * slot).sum(0) / w.sum(); G = (covs - cov) * 100
    h1 = G[THU].mean() - G[OTH].mean()
    Gc = 1 - slot[:, WIN].mean(1); idx = np.where(static)[0]; tq = pd.qcut(w[idx], 3, labels=False, duplicates='drop')
    lo = idx[tq == 0]; hi = idx[tq == tq.max()]
    h4 = ((w[lo] * Gc[lo]).sum() / w[lo].sum() - (w[hi] * Gc[hi]).sum() / w[hi].sum()) * 100
    return dict(static=round(float(covs * 100), 2), H1=round(float(h1), 3), H4=round(float(h4), 3), meanG_W=round(float(G[WIN].mean()), 3))

def slots_chunked(tree, P, r, O, chunk=40000):
    """Memory-light: per chunk of cells, query neighbours, OR their weekly schedules, discard lists."""
    flat = O.reshape(len(O), -1); s = np.zeros((len(P), 336), bool); kc = np.zeros(len(P), np.int32)
    for a in range(0, len(P), chunk):
        nb = tree.query_ball_point(P[a:a + chunk], r)
        for j, x in enumerate(nb):
            kc[a + j] = len(x)
            if x: s[a + j] = flat[x].any(0)
        del nb
    return s, kc
