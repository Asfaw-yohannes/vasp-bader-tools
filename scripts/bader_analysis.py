#!/usr/bin/env python
"""
bader_analysis.py -- per-atom Bader charges from a VASP + Bader run.

Reads POSCAR (structure), ACF.dat (Bader electrons per atom) and the POTCAR
used in the calculation (valence electrons, ZVAL), and writes a table
CHARGE_ANALYSIS.txt with, for every atom:

    index   symbol   Z   frozen   valence   Bader_valence   Bader_charge

    Z              atomic number
    frozen         core electrons kept frozen in the PAW potential (Z - ZVAL)
    valence        valence electrons in the POTCAR (ZVAL)
    Bader_valence  electrons assigned to the atom by Bader (ACF.dat)
    Bader_charge   net charge = Z - frozen - Bader_valence = ZVAL - Bader_valence
                   (positive: electrons lost; negative: electrons gained)

Indices start at 0 and follow the atom order in POSCAR.

Usage:
    python bader_analysis.py
    python bader_analysis.py --poscar CONTCAR --potcar POTCAR --acf ACF.dat -o CHARGE_ANALYSIS.txt
"""
import argparse
import sys

from ase.io import read


def read_potcar_zval(potcar='POTCAR'):
    """Return [(label, ZVAL), ...] in the order the potentials appear in POTCAR."""
    entries, label = [], None
    with open(potcar) as fh:
        for line in fh:
            if 'TITEL' in line:
                # e.g. "TITEL  = PAW_PBE Cu_pv 06Sep2000"
                label = line.split('=')[1].split()[1]
            elif 'ZVAL' in line:
                zval = float(line.split('ZVAL')[1].split('=')[1].split()[0])
                entries.append((label, zval))
    if not entries:
        sys.exit(f'No ZVAL entries found in {potcar}.')
    return entries


def read_acf(acf='ACF.dat'):
    """Return the Bader electron count of each atom, in ACF.dat order."""
    electrons = []
    with open(acf) as fh:
        for line in fh:
            parts = line.split()
            if len(parts) >= 5 and parts[0].isdigit():
                electrons.append(float(parts[4]))
    return electrons


def zval_per_atom(symbols, potcar_entries):
    """Assign a ZVAL to every atom.

    POSCAR lists atoms in species blocks and POTCAR has one potential per
    block, in the same order, so blocks are matched one-to-one. If the counts
    do not match, fall back to matching by element name.
    """
    blocks = []
    for s in symbols:
        if not blocks or blocks[-1][0] != s:
            blocks.append([s, 0])
        blocks[-1][1] += 1

    if len(blocks) == len(potcar_entries):
        zvals = []
        for (sym, n), (label, zval) in zip(blocks, potcar_entries):
            if label.split('_')[0] != sym:
                sys.exit(f'POSCAR species {sym} does not match POTCAR entry {label}.')
            zvals += [zval] * n
        return zvals

    by_element = {}
    for label, zval in potcar_entries:
        by_element.setdefault(label.split('_')[0], zval)
    try:
        return [by_element[s] for s in symbols]
    except KeyError as missing:
        sys.exit(f'No POTCAR entry for element {missing}.')


def analyse(poscar='POSCAR', acf='ACF.dat', potcar='POTCAR', out='CHARGE_ANALYSIS.txt'):
    """Build the charge table, write it to `out` and return it as a list of dicts."""
    atoms = read(poscar)
    symbols = atoms.get_chemical_symbols()
    electrons = read_acf(acf)
    if len(electrons) != len(atoms):
        sys.exit(f'{acf} has {len(electrons)} atoms but {poscar} has {len(atoms)}.')
    zvals = zval_per_atom(symbols, read_potcar_zval(potcar))

    rows = []
    for i, (sym, z, zval, bader) in enumerate(zip(symbols, atoms.numbers, zvals, electrons)):
        frozen = z - zval
        rows.append(dict(index=i, symbol=sym, Z=int(z), frozen=frozen, valence=zval,
                         bader_valence=bader, charge=zval - bader))

    with open(out, 'w') as fh:
        fh.write('index(from POSCAR)\tChemical symbol\tZ\tfrozen\tvalence\t'
                 'Bader_valence\tBader_charge (Z-frozen-Bader_valence)\n')
        for r in rows:
            fh.write(f"{r['index']}\t{r['symbol']}\t{r['Z']}\t{r['frozen']:.1f}\t"
                     f"{r['valence']:.1f}\t{r['bader_valence']:.4f}\t{r['charge']:+.4f}\n")
    return rows


def main():
    p = argparse.ArgumentParser(description='Per-atom Bader charges from ACF.dat.')
    p.add_argument('--poscar', default='POSCAR', help='structure file (default: POSCAR)')
    p.add_argument('--acf', default='ACF.dat', help='Bader output (default: ACF.dat)')
    p.add_argument('--potcar', default='POTCAR', help='POTCAR used in the run (default: POTCAR)')
    p.add_argument('-o', '--out', default='CHARGE_ANALYSIS.txt', help='output table')
    a = p.parse_args()

    rows = analyse(a.poscar, a.acf, a.potcar, a.out)
    total = sum(r['charge'] for r in rows)
    print(f'Wrote {a.out} ({len(rows)} atoms). Sum of Bader charges: {total:+.4f} e (should be ~0).')


if __name__ == '__main__':
    main()
