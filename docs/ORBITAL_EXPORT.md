# Radial functions of the orbitals as tables (`acorb`)

`acorb` writes the radial functions of an ATOMCI run as plain tables for a plotting program
(gnuplot, matplotlib, a spreadsheet): the basis functions themselves, the orbitals of TR, and any
vector set of the vector file (Hartree–Fock, MCSCF, natural orbitals). With occupation numbers
it also writes the radial electron density. It draws nothing itself.

There are two programs, which write the same files:

| | reads | use it for |
|---|---|---|
| `c/build/acorb` (C) | the binary files `fort.18`, `fort.21`, the vector file (unit 27, e.g. `atom.NO`) | everything from the binary files; occupations given with `--occ` |
| `scripts/acorb/acorb.py` (Python, numpy) | the same, and the printed output, text basis files and density tables | occupation numbers and orbital energies from the printed output, runs whose binary files were not kept, density differences |

`make` in `c/` builds `acorb`; `make install` copies `acorb.py` to `$ATOMCI_HOME/bin`.
`make -C c check-acorb` compares the two programs (below).

## 1. Examples

```sh
# the vector sets of a vector file
acorb --ivcs atom.NO --list-sets
#   SET   1 | ''                | S:9/9 P:7/7 D:5/5 ...      (orbitals/basis functions per l)
#   SET   3 | 'F- PASS2 NO'     | S:9/9 P:7/7 D:5/5 ...

# the contracted basis functions
acorb --ao fort.18 --basis-only --select S:1-4 P:1-4 --rmax 12 -o f_basis

# Hartree-Fock orbitals (set 1) and the density of 1s2 2s2 2p6, 1s as the core
acorb --ao fort.18 --ivcs atom.NO --set 1 --occ S:2,2 P:6 --core S:1 --rmax 12 -o f_hf

# natural orbitals (set 3) with the occupation numbers printed by RSMAIN
acorb.py --ao fort.18 --ivcs atom.NO --set 3 --out run.out --out-kind no \
         --core S:1 --select S:1,2,3 P:1,2,3 D:1 --rmax 12 -o f_no

# the change of the density by correlation
acorb.py --diff-density f_no_density.tsv f_hf_density.tsv -o f_drho

# the orbitals of TR (unit 21), log grid, as CSV
acorb --ao fort.18 --vec fort.21 --grid log --rmin 1e-4 --rmax 30 --nr 400 --format csv -o b_tr
```

`fort.18` is the AO integral file (unit 18): only its first record, the basis, is read.
`fort.21` is written by TR (unit NFTRC2). The vector file is the unit the deck opens for
`STORE`/`GET` (often 27). The occupation numbers and orbital energies are in none of the binary
files: give them with `--occ`, or let `acorb.py --out` take them from the printed output
(`--out-kind no`: the natural orbitals of `RSMAIN`, the last pass unless `--pass-index`;
`--out-kind hf`: eigenvalues of `MCMAIN`). `acorb.py --out` alone, without binary files, reads the
vectors from the printed output (about 7 digits).

## 2. Options

| option | |
|---|---|
| `--ao FILE` | the basis from `fort.18` (STO or GTO, found from the record) |
| `--basis-only` / `--vec FILE` / `--ivcs FILE [--set N]` | what to write: the basis functions, the orbitals of TR, or vector set N (default: the last) |
| `--list-sets` | with `--ivcs`: the sets of the file |
| `--grid linear\|log`, `--rmin`, `--rmax`, `--nr`, `--dr`, `--h` | the grid in bohr: linear (default 0 to 10, 2001 points; `--dr` the step) or logarithmic (default `--rmin` 1e-5; `--h` the step in ln r) |
| `--select S:1,2 P:1-3 ...` | orbitals to write, counted from 1 within each l (default: all) |
| `--l-max L`, `--occ-min X` | only l ≤ L; only orbitals with occupation ≥ X |
| `--occ S:2,2 P:6 ...` | occupations per l, the rest 0; they give the density file |
| `--core S:1 ...` | the first orbitals of each l that count as core (`rho_core`, `rho_valence`) |
| `--sign peak\|outer\|raw` | sign of each orbital: the largest lobe of rR positive (default), the outermost lobe positive, or as stored |
| `--format tsv\|csv`, `--columns R,rR,P`, `--digits D` | file format, columns per orbital, digits of the numbers (default 10) |
| `-o PREFIX` | the output files (default `acorb_out`) |
| `--bas FILE`, `--z Z`, `--out FILE`, `--out-kind`, `--pass-index`, `--diff-density A B` | `acorb.py` only |

## 3. Files

`PREFIX_orbitals.tsv`: the column `r_bohr`, then for each orbital `R_P2`, `rR_P2`, `P_P2`
(R(r) in bohr^-3/2, rR, and P = r²R² in bohr^-1). Lines starting with `#` describe the run;
gnuplot, `numpy.loadtxt` and pandas (`comment="#"`) skip them.

`PREFIX_density.tsv` (with occupations): `rho_total` = Σ n P(r), whose integral is the number of
electrons; `rho_core` and `rho_valence` with `--core`; `rho_S`, `rho_P`, ... per l. All orbitals
with an occupation count, whatever `--select` chooses.

`PREFIX_summary.json`: for each orbital written, its label, l, index, occupation, orbital energy
(`acorb.py --out-kind hf` only), and

- `norm_analytic` and the moments `r_mean`, `r2_mean`, `r_rms`, `rinv_mean`, `r_m3_mean` (l ≥ 1),
  from the integrals over pairs of basis functions (exact, not on the grid);
- `norm_grid` (∫P dr on the grid, up to rmax), `r_peak`, `P_peak`;
- `nodes` beyond 0.01 bohr where |rR| is not negligible, `in_out_split` (the probability inside and
  outside the outermost node and the peaks on either side), `tail_prob` (∫P dr beyond 1.5, 2, 3 and
  4 bohr);
- for `--basis-only`: the power n and the exponents of each function.

A vector set that was stored before TR orthonormalized it (for example the input vectors of
`samples/native/boron`, set 1) is written as it is; its `norm_analytic` shows how far from 1 it is.

## 4. Checks

`make -C c check-acorb` (`c/tests/acorb/`) runs both programs on two runs kept in the repository —
F⁻ with a GTO basis (HF and two SD-CI passes) and B with the STO basis of `samples/native/boron` —
and checks that

- the two programs write the same columns and JSON entries, to 1e-11;
- the vectors after TR, the HF orbitals and the natural orbitals are orthonormal (1e-11);
- the basis of `fort.18` is that of the text basis file (1e-12);
- the binary vectors are those printed in the output (|⟨bin|txt⟩| = 1 to 1e-7);
- the occupation numbers add up to the number of electrons.

`acorb.py` was written by the user who asked for the tool, as the reference implementation;
`acorb` is the C version of it.
