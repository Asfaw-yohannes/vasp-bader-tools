#!/usr/bin/env python
"""
Charge density difference for an adsorption complex:

    Δρ = ρ(complex) − ρ(clean slab) − ρ(adsorbate)

Inputs: three CHGCAR files from static runs on the SAME cell and FFT grid
(same structure, ENCUT, PREC), with atoms at identical positions.

Usage:
    python charge_difference.py complex/CHGCAR slab/CHGCAR adsorbate/CHGCAR
    python charge_difference.py complex/CHGCAR slab/CHGCAR adsorbate/CHGCAR -o CHGDIFF.vasp

Outputs
  CHGDIFF.vasp        Δρ in CHGCAR format -> open in VESTA, show isosurfaces
  delta_rho_z.dat     planar-averaged Δρ(z) and cumulative charge Δq(z)
  delta_rho_z.png     plot of both (publication-ready, 600 dpi)
"""
import argparse
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# ---------------- Command line ----------------
ap = argparse.ArgumentParser(description='Charge density difference: complex - slab - adsorbate.')
ap.add_argument('complex', nargs='?', default='complex/CHGCAR', help='CHGCAR of the adsorption complex')
ap.add_argument('slab', nargs='?', default='slab/CHGCAR', help='CHGCAR of the clean slab/sheet')
ap.add_argument('adsorbate', nargs='?', default='adsorbate/CHGCAR', help='CHGCAR of the isolated adsorbate')
ap.add_argument('-o', '--out', default='CHGDIFF.vasp', help='output file for VESTA (default: CHGDIFF.vasp)')
args = ap.parse_args()
COMPLEX, SLAB, ADSORBATE, OUT = args.complex, args.slab, args.adsorbate, args.out


def read_chgcar(path):
    """Return (header_lines, grid (nx,ny,nz), data in VASP order, cell, frac positions, counts)."""
    with open(path) as f:
        lines = f.readlines()
    scale = float(lines[1])
    cell = np.array([[float(x) for x in lines[i].split()] for i in (2, 3, 4)]) * scale
    # line 5 = element symbols (VASP 5+), line 6 = counts
    counts = [int(x) for x in lines[6].split()]
    nat = sum(counts)
    start = 8 if lines[7].strip()[0] in 'SsDdCcKk' else 7
    if lines[start - 1].strip()[0] in 'Ss':        # "Selective dynamics" line present
        start += 1
    pos = np.array([[float(x) for x in lines[start + i].split()[:3]] for i in range(nat)])
    i = start + nat
    while not lines[i].strip():
        i += 1
    grid = tuple(int(x) for x in lines[i].split())
    header = lines[:i + 1]
    ntot = grid[0] * grid[1] * grid[2]
    vals, j = [], i + 1
    while len(vals) < ntot:
        vals.extend(lines[j].split())
        j += 1
    data = np.array(vals[:ntot], float)            # x fastest, then y, then z
    return header, grid, data, cell, pos, counts


hc, gc, dc, cell, pos, counts = read_chgcar(COMPLEX)
_,  gs, ds, _, _, _ = read_chgcar(SLAB)
_,  ga, da, _, _, _ = read_chgcar(ADSORBATE)
if not (gc == gs == ga):
    raise SystemExit(f'FFT grids differ: complex {gc}, slab {gs}, adsorbate {ga}. '
                     'Rerun with the same ENCUT/PREC or set NGXF/NGYF/NGZF explicitly.')

diff = dc - ds - da                                  # still in CHGCAR units (rho * V_cell)

# ---------------- Write CHGDIFF in CHGCAR format (VESTA reads it directly) ----------------
with open(OUT, 'w') as f:
    f.writelines(hc)
    for k in range(0, diff.size, 5):
        f.write(' '.join(f'{v: .11E}' for v in diff[k:k + 5]) + '\n')

# ---------------- Planar average along z ----------------
nx, ny, nz = gc
vol = abs(np.linalg.det(cell))
rho = diff.reshape((nz, ny, nx)) / vol               # e / Å^3
area = vol / np.linalg.norm(cell[2])                 # area of the a-b plane (Å^2)
dz = np.linalg.norm(cell[2]) / nz
z = np.arange(nz) * dz
drho_z = rho.mean(axis=(1, 2)) * area                # e / Å   (integrated over x-y)
dq_z = np.cumsum(drho_z) * dz                        # e       cumulative from z = 0

np.savetxt('delta_rho_z.dat', np.column_stack([z, drho_z, dq_z]),
           header='z(A)  delta_rho_planar(e/A)  cumulative_delta_q(e)', fmt='%12.6f')

# ---------------- Plot ----------------
plt.rcParams.update({'font.size': 11, 'font.family': 'sans-serif'})
fig, ax1 = plt.subplots(figsize=(6.5, 4))
ax1.fill_between(z, drho_z, where=drho_z >= 0, interpolate=True, color='#D9A21B', alpha=0.85, lw=0, label='accumulation')
ax1.fill_between(z, drho_z, where=drho_z < 0, interpolate=True, color='#2B8CBE', alpha=0.85, lw=0, label='depletion')
ax1.axhline(0, color='0.3', lw=0.8)
ax1.set_xlabel('z (Å)')
ax1.set_ylabel(r'Planar-averaged $\Delta\rho$ (e/Å)')

ax2 = ax1.twinx()
ax2.plot(z, dq_z, color='k', lw=1.4, label=r'$\Delta q(z)$')
ax2.set_ylabel(r'Cumulative $\Delta q$ (e)')

# mark the atomic layers of the complex (thin ticks at the top)
zat = (pos @ cell)[:, 2]
for zz in zat:
    ax1.axvline(zz, ymin=0.96, ymax=1.0, color='0.4', lw=0.8)

h1, l1 = ax1.get_legend_handles_labels()
h2, l2 = ax2.get_legend_handles_labels()
ax1.legend(h1 + h2, l1 + l2, frameon=False, fontsize=9, loc='lower left')
ax1.set_xlim(z.min(), z.max())
fig.tight_layout()
fig.savefig('delta_rho_z.png', dpi=600)

print(f'Grid {gc}, cell volume {vol:.2f} Å^3')
print(f'Integral of Δρ over the cell: {dq_z[-1]:+.4f} e (should be ~0)')
print(f'Wrote {OUT}, delta_rho_z.dat, delta_rho_z.png')
