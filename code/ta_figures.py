"""261212TA - Figures 1 and 2 from the pipeline outputs (plain matplotlib).

Usage: python ta_figures.py OUTDIR
Inputs (written by ta_confirm.py): results_json/primary.json, results_json/h3.json,
primary_state.npz, mesh_cells_gc.npz in ta_core.ROOT. Figures are 7.2 in wide at 400 dpi.
"""
import os, sys, json
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ta_core as tc

ROOT = tc.ROOT; RES = f"{ROOT}/results_json"
plt.rcParams.update({'font.size': 9, 'axes.labelsize': 9, 'axes.titlesize': 9, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
                     'legend.fontsize': 7, 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False,
                     'axes.titlelocation': 'left', 'savefig.dpi': 400, 'savefig.bbox': 'tight', 'pdf.fonttype': 42})
BLUE, ORANGE, GREY = '#1f4e79', '#c55a11', '#6B6B6B'


def letter(ax, s, dx=-0.18):
    ax.text(dx, 1.02, s, transform=ax.transAxes, fontsize=10, fontweight='bold', va='bottom')


def figure1(out):
    p = json.load(open(f"{RES}/primary.json")); h3 = json.load(open(f"{RES}/h3.json"))
    cov = np.array(p['cov_curve']); static = p['static']; byk = pd.DataFrame(h3['byk'])
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.0), gridspec_kw=dict(width_ratios=[1.9, 1], wspace=0.42))
    x = np.arange(336) / 48
    a.plot(x, cov, color=BLUE, lw=1.0); a.axhline(static, color=GREY, lw=0.9, ls='--')
    a.text(6.97, static + 1.2, f'ignoring hours: {static:.1f}%', ha='right', va='bottom', color=GREY, fontsize=7)
    a.set_xticks(np.arange(7) + 0.5); a.set_xticklabels(['Mon', 'Tue', 'Wed', 'Thu', 'Fri', 'Sat', 'Sun'])
    for d in range(1, 7): a.axvline(d, color='#DDDDDD', lw=0.5, zorder=0)
    a.set_xlim(0, 7); a.set_ylim(0, 106); a.set_ylabel('Population with an open clinic\nwithin 4 km (%)')
    a.set_title('Access by half-hour across the week')
    b.plot(byk.k, byk.obs * 100, 'o', ms=3.5, color=BLUE, label='observed')
    b.plot(byk.k, byk.ind * 100, '-', color='#999999', lw=1.0, label='independent')
    b.plot(byk.k, byk.bb * 100, '--', color=ORANGE, lw=1.2, label='beta-binomial')
    b.set_xlabel('Clinics within 4 km (k)'); b.set_ylabel('Daytime slots with all\nk clinics closed (%)')
    b.set_title('Extra clinics count for less'); b.legend(loc='upper right'); b.set_xlim(0.5, 21); b.set_ylim(0, 40)
    letter(a, 'A'); letter(b, 'B')
    fig.savefig(f"{out}/Figure1.png"); plt.close(fig)


def figure2(out):
    z = np.load(f"{ROOT}/primary_state.npz"); slot, k = z['slot'], z['k']
    m = np.load(f"{ROOT}/mesh_cells_gc.npz"); w, lat, lon = m['pop'], m['lat'], m['lon']
    WIN = np.array(tc.WIN); st = k > 0; Gc = 1 - slot[:, WIN].mean(1)
    res, x0, x1, y0, y1 = 0.05, 128.5, 146.0, 30.5, 45.6
    ix = ((lon - x0) / res).astype(int); iy = ((lat - y0) / res).astype(int); nx = int((x1 - x0) / res); ny = int((y1 - y0) / res)
    inb = (ix >= 0) & (ix < nx) & (iy >= 0) & (iy < ny)
    num = np.zeros((ny, nx)); den = np.zeros((ny, nx)); anyp = np.zeros((ny, nx))
    mm = inb & st; np.add.at(num, (iy[mm], ix[mm]), w[mm] * Gc[mm]); np.add.at(den, (iy[mm], ix[mm]), w[mm])
    np.add.at(anyp, (iy[inb], ix[inb]), w[inb])
    grid = np.where(den > 0, num / np.maximum(den, 1e-9) * 100, np.nan); nocl = np.where((den == 0) & (anyp > 0), 1.0, np.nan)
    idx = np.where(st)[0]; dec = pd.qcut(w[idx], 10, labels=False, duplicates='drop')
    g = [np.average(Gc[idx][dec == i], weights=w[idx][dec == i]) * 100 for i in range(10)]
    med = [np.median(w[idx][dec == i]) for i in range(10)]
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.9), gridspec_kw=dict(width_ratios=[1.25, 1], wspace=0.25))
    a.imshow(nocl, origin='lower', extent=[x0, x1, y0, y1], cmap=LinearSegmentedColormap.from_list('g', ['#BBBBBB', '#BBBBBB']), interpolation='nearest')
    im = a.imshow(grid, origin='lower', extent=[x0, x1, y0, y1], cmap='magma_r', vmin=0, vmax=60, interpolation='nearest')
    a.set_aspect(1 / np.cos(np.deg2rad(37.5))); a.set_xticks([]); a.set_yticks([])
    for sp in a.spines.values(): sp.set_visible(False)
    cax = a.inset_axes([0.55, 0.08, 0.4, 0.035]); cb = fig.colorbar(im, cax=cax, orientation='horizontal'); cb.set_ticks([0, 20, 40, 60])
    cb.set_label('Daytime slots without\nan open clinic (%)', fontsize=7)
    a.set_title('    Where open hours leave gaps')
    a.text(0.02, 0.97, 'grey: no clinic within\n4 km at any time', transform=a.transAxes, fontsize=7, va='top', color='#4D4D4D')
    b.plot(np.arange(1, 11), g, 'o-', color=BLUE, ms=3.5, lw=1.2)
    b.set_xticks([1, 4, 7, 10]); b.set_xticklabels([f'{i}\n({med[i - 1]:.0f})' for i in (1, 4, 7, 10)])
    b.set_xlabel('Cell population decile\n(median residents per 500 m cell)')
    b.set_ylabel('Mon–Sat 09:00–17:30 slots with no\nopen clinic within 4 km (%)'); b.set_ylim(0, 33); b.margins(x=0.06)
    b.set_title('Sparse areas lose more hours')
    letter(a, 'A', dx=-0.03); letter(b, 'B')
    fig.savefig(f"{out}/Figure2.png"); plt.close(fig)


if __name__ == '__main__':
    out = sys.argv[1] if len(sys.argv) > 1 else '.'
    os.makedirs(out, exist_ok=True)
    print('[1/2] Figure 1'); figure1(out)
    print('[2/2] Figure 2'); figure2(out)
