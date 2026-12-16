#!/usr/bin/env python
"""
bader_execute.py -- run the full Bader workflow and sum charges of atom groups.

Steps:
  1. chgsum.pl AECCAR0 AECCAR2      -> CHGCAR_sum  (VTST scripts)
  2. bader CHGCAR -ref CHGCAR_sum   -> ACF.dat     (Henkelman Bader code)
  3. bader_analysis                 -> CHARGE_ANALYSIS.txt
  4. Sum the Bader charges of chosen atoms (e.g. an adsorbed molecule)

Atom indices start at 0 and follow POSCAR order (same as CHARGE_ANALYSIS.txt).
Groups accept single indices and ranges: "40,41"  or  "36-41,45".

Usage:
    python bader_execute.py                      # interactive, as before
    python bader_execute.py --group 40,41        # non-interactive, prints and exits
    python bader_execute.py --skip-bader --group 36-41 --group 42,43
"""
import argparse
import shutil
import subprocess
import sys

from bader_analysis import analyse


def run(cmd):
    exe = cmd.split()[0]
    if shutil.which(exe) is None:
        sys.exit(f'"{exe}" not found on PATH. Install it or run with --skip-bader.')
    print(f'$ {cmd}')
    subprocess.run(cmd, shell=True, check=True)


def parse_indices(spec, n_atoms):
    """'1,2,5-7' -> [1, 2, 5, 6, 7]."""
    idx = []
    for part in spec.replace(' ', '').split(','):
        if not part:
            continue
        if '-' in part:
            lo, hi = part.split('-')
            idx += range(int(lo), int(hi) + 1)
        else:
            idx.append(int(part))
    bad = [i for i in idx if not 0 <= i < n_atoms]
    if bad:
        raise ValueError(f'indices out of range 0-{n_atoms - 1}: {bad}')
    return idx


def group_charge(rows, spec):
    idx = parse_indices(spec, len(rows))
    total = sum(rows[i]['charge'] for i in idx)
    atoms = ' '.join(f"{rows[i]['symbol']}{i}" for i in idx)
    print(f'\nAtoms: {atoms}')
    print(f'Charge of group [{spec}] = {total:+.4f} e\n')
    return total


def main():
    p = argparse.ArgumentParser(description='Run Bader analysis and sum group charges.')
    p.add_argument('--skip-bader', action='store_true',
                   help='skip chgsum.pl and bader (reuse existing ACF.dat)')
    p.add_argument('--group', action='append', default=[],
                   help='atom indices to sum, e.g. 40,41 or 36-41 (repeatable)')
    p.add_argument('--poscar', default='POSCAR')
    p.add_argument('--potcar', default='POTCAR')
    a = p.parse_args()

    if not a.skip_bader:
        run('chgsum.pl AECCAR0 AECCAR2')
        run('bader CHGCAR -ref CHGCAR_sum')

    rows = analyse(poscar=a.poscar, potcar=a.potcar)
    print(f'Wrote CHARGE_ANALYSIS.txt ({len(rows)} atoms). '
          f'Sum of Bader charges: {sum(r["charge"] for r in rows):+.4f} e')

    if a.group:
        for spec in a.group:
            group_charge(rows, spec)
        return

    while True:
        spec = input('Check charge of molecule (indices, e.g. 1,2,3 or 36-41): ')
        try:
            group_charge(rows, spec)
        except ValueError as err:
            print(f'Invalid input: {err}')
        if input('Again? (yes/no) ').strip().lower() not in ('yes', 'y'):
            break


if __name__ == '__main__':
    main()
