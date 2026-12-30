# Pair densities of a CI state (`ac2rdm`, `acpair`)

Where one electron is when another is at a given place: the angle between two electrons and the
correlation hole, from the full CI vector of an ATOMCI run. Two C programs, built by `make` in `c/`:

- `ac2rdm` reads the energy expression (`fort.15`) and the integrals (`fort.16`), solves the CI
  and writes the spin-summed two-particle density as a text file;
- `acpair` reads that file and the orbitals (`fort.18`, `fort.21`) and writes tables for a plotting
  program and a JSON summary.

The Fortran programs are not changed and need no option: run ATOMCI as usual and keep the four files.
They are overwritten by every pass of a deck, so they describe the **last** pass.

## 1. Example

```sh
ac2rdm CFPTBL fort.15 fort.16 -o ci.2RDM               # the lowest root
ac2rdm CFPTBL fort.15 fort.16 --csf main -o hf.2RDM    # the leading CSF alone
acpair --ao fort.18 --vec fort.21 --rdm2 ci.2RDM --ref hf.2RDM --rmax 6 -o f_anion
```

```gnuplot
plot 'f_anion_angular.tsv' using 'theta_deg':'dP_cos_valence' with lines
set pm3d map; splot 'f_anion_2d_hole.tsv' using 2:1:4
```

`--csf main` is the Hartree–Fock density only when the leading CSF is the HF configuration **and** the
orbitals of the pass are the HF orbitals (a pass after `&MC`, not one on natural orbitals). Its energy,
in the header of the file, must be the HF energy. Otherwise take the HF file from a separate HF pass and
give that pass's vectors with `--ref-vec`.

## 2. Formulas

The energy expression holds, for every pair of CSFs, the coefficients of the integrals
R^k(ij;pq) (i, p on electron 1; j, q on electron 2). With the CI vector c,

    Γ^k(ij;pq) = Σ_IJ c_I c_J (coefficient of R^k(ij;pq) in H_IJ),     E_ee = Σ Γ^k(ij;pq) R^k(ij;pq).

The coefficients are the same for any radial functions and any interaction f(r1, r2, θ12), so Γ also
gives the density of electron pairs,

    ρ2(r1, r2, θ) = Σ_k (2k+1) P_k(cos θ) Σ Γ^k(ij;pq) r1² R_i R_p(r1) r2² R_j R_q(r2),

symmetrized in the two electrons, with the volume element dr1 dr2 (sin θ/2) dθ. Its integral is
N(N−1)/2. Over both radii,

    P(cos θ) = Σ_k (2k+1) A_k P_k(cos θ),   A_k = Σ Γ^k(ij;pq) S_ip S_jq,   ⟨cos θ⟩ = A_1/A_0,

S the overlaps of the radial functions, also between different l.

- For an open shell the density is the average over the directions of L and S. It is not the
  density of one M_L.
- It is the sum over the spins. The energy expression alone does not separate parallel and
  antiparallel spins.

## 3. `ac2rdm CFPTBL fort.15 fort.16 [options]`

| option | |
|---|---|
| `--root N` | the state (default 1) |
| `--csf N`, `--csf main` | one CSF instead of the CI vector; `main` is that of the largest weight in the root |
| `--thr X` | leave out elements below X (default 1e-12) |
| `--dense N` | LAPACK up to N CSFs (default 1500), Davidson above |
| `-o FILE` | default `atom.2RDM` |

Lines with `#` describe the run; then `li i  lj j  lp p  lq q  k  gamma_k`, l from 0, orbitals from 1 within
each l, as `acorb` counts them on `fort.21`. Each integral has one row, with the equivalent orders
added up (`STORAGE_MODE: CANONICAL_UNIQUE`): the plain sum of gamma_k R^k is E_ee, and the sum of the rows
with k = 0, i = p, j = q is N(N−1)/2.

Every run checks E1 + E_ee = E, the number of pairs, and the partial trace against the one-particle
density, and ends with status 1 if one fails. The program solves for the whole CSF list of `fort.15`: compare
the energy it prints with the one of the listing.

## 4. `acpair --ao fort.18 --vec fort.21 --rdm2 FILE [options]`

| option | |
|---|---|
| `--ref FILE`, `--ref-vec fort.21` | a second density; the differences are `--rdm2` minus `--ref`. `--ref-vec` when it has other orbitals |
| `--core S:1,2 P:1`, `--core none` | the core orbitals, **numbered as in `fort.21`**; default: the shells closed in every CSF |
| `--r1 R`, `peak`, `mean` | the place of electron 1 in the hole: bohr, or the peak (default) or mean radius of the valence density of `--ref` |
| `--rmax`, `--nr`, `--ntheta`, `--ntheta2` | grids: radius to 6 bohr in 121 points, 181 angles (1D), 91 (2D) |
| `--radial` | also the table in r1 and r2 |
| `--digits D`, `-o PREFIX` | digits (10), output names (`acpair_out`) |

The orbitals of `fort.21` follow the input `MPOB`, and 1s is often the last s orbital, not the first. The default
finds the core by itself; a `--core` orbital that is not full is refused, with the list of the full ones.

| file | |
|---|---|
| `PREFIX_angular.tsv` | `P_cos_*`: pairs per d(cos θ)/2; `P_sin_*` = `P_cos` sin θ/2, per radian; `dP_*` the differences; `P_k<k>` (`dP_k<k>`) the terms of each k. `total` and `valence` (no core orbital in the pair). They count pairs: divide by the number of pairs for a mean pair |
| `PREFIX_2d_hole.tsv` | `rho2_cond` = 2ρ2(r1, r2, θ)/ρ1(r1), the other N−1 electrons with one at r1; `drho2_cond` = 2(ρ2 − ρ2_ref)/ρ1_ref(r1); `dcond` = the difference of the two `rho2_cond`, whose integral is 0 |
| `PREFIX_radial.tsv` | `G`(r1, r2), the angle integrated (the k = 0 part), and `dG` |
| `PREFIX_pair_summary.json` | number of pairs, E_ee by quadrature with the orbitals and from the CI, ⟨cos θ⟩, ⟨1/r12⟩, A_k, differences |

`acpair` stops when the density and the orbitals do not belong together (number of pairs, E_ee, orthonormality).

## 5. Checks

`make -C c check-pair` (`c/tests/pair/`, numpy) compares with formulas that use none of the angular
code of ATOMCI2:

- He, full CI in s, p, d, f functions: the wavefunction is solved in the script on a radial grid, and
  |Ψ|² agrees with the tables in the angle, in (r1, r2) and in the hole (1e-10);
- Ne, Hartree–Fock: A_k by the closed-shell formula (1e-14);
- C 2p² ³P: P(cos θ) = (3/2) sin² θ;
- the sum rules, E_ee from the orbitals (1e-12), Davidson against LAPACK, and the refusals.
