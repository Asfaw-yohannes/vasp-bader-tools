# vasp-bader-tools

Small Python scripts for charge analysis of VASP calculations:

| Script | What it does |
|---|---|
| `scripts/bader_execute.py` | Runs the full Bader workflow (`chgsum.pl` → `bader` → analysis) and sums the charge of chosen atom groups, e.g. an adsorbed molecule |
| `scripts/bader_analysis.py` | Turns `ACF.dat` into a per-atom table of Bader charges (`CHARGE_ANALYSIS.txt`) |
| `scripts/charge_difference.py` | Charge density difference Δρ = ρ(complex) − ρ(slab) − ρ(adsorbate): writes a VESTA-ready file and a planar-averaged Δρ(z) plot with cumulative charge transfer |

## Requirements

- Python ≥ 3.8 with `numpy`, `matplotlib`, `ase` (`pip install -r requirements.txt`)
- For the Bader workflow:
  - [Bader program](https://theory.cm.utexas.edu/henkelman/code/bader/) (`bader`) on your `PATH`
  - [VTST scripts](https://theory.cm.utexas.edu/vtsttools/scripts.html) (`chgsum.pl`) on your `PATH`
- VASP output files (not included in this repository; see below)

## 1. Bader charge analysis

### VASP run

Run a static (single-point) calculation on the relaxed structure with:

```
LAECHG = .TRUE.   ! writes AECCAR0 (core) and AECCAR2 (valence)
LCHARG = .TRUE.   ! writes CHGCAR
ADDGRID = .TRUE.  ! finer support grid for augmentation charges
NSW = 0 ; IBRION = -1
```

For accurate charges, check that the sum of all Bader charges is close to zero; if not, increase the FFT grid (`NGXF`, `NGYF`, `NGZF`).

### Analysis

In the calculation folder (containing `POSCAR`, `POTCAR`, `CHGCAR`, `AECCAR0`, `AECCAR2`):

```bash
python bader_execute.py                       # interactive: asks for atom indices
python bader_execute.py --group 40,41         # non-interactive
python bader_execute.py --group 36-41 --group 42,43   # several groups
python bader_execute.py --skip-bader --group 40,41    # reuse an existing ACF.dat
```

Or only build the table from an existing `ACF.dat`:

```bash
python bader_analysis.py                      # uses POSCAR, POTCAR, ACF.dat
python bader_analysis.py --poscar CONTCAR
```

**Output — `CHARGE_ANALYSIS.txt`** (tab-separated):

| Column | Meaning |
|---|---|
| `index` | atom index, **starting at 0**, in POSCAR order |
| `Z` | atomic number |
| `frozen` | core electrons frozen in the PAW potential (Z − ZVAL) |
| `valence` | valence electrons in the POTCAR (ZVAL) |
| `Bader_valence` | electrons assigned to the atom by Bader |
| `Bader_charge` | net charge = ZVAL − Bader_valence (positive: electrons lost, negative: electrons gained) |

Valence electrons are read from the `POTCAR` in the calculation folder, so variants such as `Cu_pv` or `O_s` are handled correctly.

## 2. Charge density difference

Run three static calculations with `LCHARG = .TRUE.`, all in the **same cell** with the **same ENCUT/PREC** (so the FFT grids match) and with atoms at **identical positions** (take the slab and adsorbate geometries from the relaxed complex):

1. the adsorption complex
2. the clean slab / sheet (adsorbate removed)
3. the isolated adsorbate (slab removed)

```bash
python charge_difference.py complex/CHGCAR slab/CHGCAR adsorbate/CHGCAR
```

**Outputs**

- `CHGDIFF.vasp` — Δρ in CHGCAR format. Open in VESTA and show isosurfaces (typical level 0.002–0.005 e/Å³; yellow = accumulation, cyan = depletion).
- `delta_rho_z.png` / `.dat` — planar-averaged Δρ(z) (integrated over the x–y plane, e/Å) and cumulative charge Δq(z) = ∫₀ᶻ Δρ dz′ (e). The minimum of Δq near the slab–adsorbate interface estimates the net charge transferred.

Use `CHGCAR` (valence density), not `CHGCAR_sum`, for the difference.

## Notes

- `POTCAR` files are licensed by VASP and must not be shared publicly; the `.gitignore` excludes them along with other large VASP outputs.
- Atom indices in all scripts start at 0.

## Citation

If you use the Bader analysis, please cite the Bader code:

- W. Tang, E. Sanville, G. Henkelman, *J. Phys.: Condens. Matter* **21**, 084204 (2009).
- E. Sanville, S. D. Kenny, R. Smith, G. Henkelman, *J. Comput. Chem.* **28**, 899–908 (2007).
- G. Henkelman, A. Arnaldsson, H. Jónsson, *Comput. Mater. Sci.* **36**, 354–360 (2006).

## License

MIT — see [LICENSE](LICENSE).
