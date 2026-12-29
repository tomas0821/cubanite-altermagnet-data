# Data for "Cubanite CuFe₂S₃: An earth-abundant altermagnet candidate with magnetic order at room temperature"

Tomas Rojas (Universidad de Costa Rica; ORCID 0000-0001-5745-4255; corresponding author) and
Ruhi Thorat (Ohio University; ORCID 0009-0004-1597-004X).

Archived on Zenodo: https://doi.org/10.5281/zenodo.25736993 (this DOI leads to the newest version; each version also has its own).
Please cite the DOI of the version that you use.

This repository contains the input and output files of the calculations reported in the article and its Supplemental
Material, the crystal structures, and the scripts that produce the tables and figures from these files. The article is in
preparation; its reference will be added here.

## Methods in brief

- **DFT:** Quantum ESPRESSO 7.2 and 7.5. Main setting: PBE+U (Dudarev form, orthogonalized atomic projectors),
  U − J = 5.05 eV on Fe and 7.05 eV on Cu ("6/8" in the article), 90/1080 Ry, 6×4×6 k-points, Gaussian smearing 0.002 Ry.
- **Cell:** 24 atoms (4 Cu, 8 Fe, 12 S), *Pcmn* axes with a = 6.46, b = 11.10, c = 6.22 Å, measured structure of McCammon
  *et al.*, Am. Mineral. 77, 937 (1992). `Fe1` is spin up and `Fe2` spin down.
- **HSE06** and **spin-orbit coupling (LDA+U):** norm-conserving pseudopotentials, 90/360 Ry.
- **Energies:** 1 Ry per cell is 3401.42 meV per formula unit. Compare total energies only between runs with the same
  pseudopotentials, functional and mesh.
- **Post-processing:** Python 3.12, numpy, scipy, matplotlib, Pillow, spglib 2.7.0, phonopy 4.4.0; OVITO 3.17.0 for the
  structure images. `requirements.txt` lists the packages.

The pseudopotential files are not included. `PSEUDOPOTENTIALS.md` gives their names, sources and MD5 sums.

## Where each result comes from

| Folder | Content | Used in |
|---|---|---|
| `qe_split_test` | Splitting in the measured structure: `fe6cu8` (main setting) and `fe45cu8` (U = 4.5 eV on Fe) | Fig. 1, Fig. 3, Fig. S1, Tables I, S1 |
| `qe_checks/c_*` | Convergence (`c_ecut120`, `c_k868`) and LDA+U (`c_lda`) | Fig. 1(c), Fig. 4, Tables I, S1 |
| `qe_checks/u_*` | Other values of U; `u_fe3cu8` means U = 3 eV on Fe and 8 eV on Cu, `u_none` no U | Tables I, S1 |
| `qe_checks/o_*` | Six collinear magnetic orders: `o_A` (observed), `o_B`, `o_C`, `o_AFD` (AF dimers), `o_FM` (parallel), `o_D` | Table S3 |
| `qe_checks/p_*`, `v_*` | Pressure at the measured cell; relaxed *Pcmn* cell with U = 4.5 eV on Fe and without U | Secs. VI, S4 |
| `qe_checks/x_*` | *Pcmn* and *Pna*2₁ with the atoms relaxed at the measured cell, with U = 4.5 eV on Fe (`x_fe45cu8_*`), with U = 6 eV on Fe only (`x_fe6cu0_*`) and without U (`x_u0_*`) | Secs. VI, S4 |
| `qe_relax_split` | Relaxed structures and their bands: `pcmn_fix`, `pna21_fix`, `p212121_fix` (measured cell), `pcmn`, `pna21` (relaxed cell) | Figs. 2, 3, 4, Tables II, S1, S4 |
| `qe_phonons` | Γ-point phonons from finite displacements for the three structures at the measured cell | Table II, Sec. S5 |
| `qe_hse` | HSE06 and matching PBE+U runs on shifted meshes: `m1` = 2×2×2, `m2` = 4×2×4, `peak` = 2×2×2 through (0.35, 0.35, 0); no structure name = measured *Pcmn*; `pcmnfix`, `pna21`, `p212121` = atoms relaxed; `pol25`, `pol50` (`ort25`, `ort50`) = relaxed *Pcmn* plus 25 % or 50 % of the distortion toward *Pna*2₁ (*P*2₁2₁2₁) ; `cu0` = U = 6 eV on Fe only; `pbeu120` = cutoffs of 120/480 Ry | Tables I, S5, Sec. S1 |
| `qe_soc` | Spin-orbit coupling (LDA+U), spins along `_a`, `_b`, `_c`: `lda_exp` and `lda_k646` (measured *Pcmn*, 4×2×4 and 6×4×6), `lda_u45` (U = 4.5 eV on Fe), `lda_pna21`; `lda_bands_a` bands and spin of each state | Fig. 4, Table III |
| `qe_proj` | Orbital character of the bands (projwfc.x) with PBE+U (`pbeu`), PBE+U without U on Cu (`pbeu_cu0`) and HSE06 (`hse`) | Secs. IV, S6 |
| `qe_hp` | Hubbard U from linear response (`q1` = 1×1×1, `q2` = 2×1×2 q-points) | Table S2 |
| `analysis` | Symmetry of the splitting on a band path (`pathcheck.py`), of the net moment (`soc_symmetry.py`), refit of the neutron data (`neutron1974.py`), test of an exchange model (`exchange_fit.py`); the `.txt` files are their outputs | Secs. III, VI, VII, Table S6 |
| `structures` | CIF files of the measured and the relaxed structures | Table S4 |
| `figures`, `manuscript` | Scripts and structure images for the figures, and the script for Tables S1 and S4 | Figs. 1–4, S1, S2 |

Each run folder holds the input (`scf.in`, `bands.in`, `relax.in`, ...) and the output with the same name; `bands.xml` holds
the eigenvalues. The `make_*.py` scripts wrote the inputs, and the `*.slurm` and `*.sh` files show how the runs were launched.
Two of the orders (`o_FM`, `o_B`) did not converge; their energies are given in the article as approximate.

**Not included:** wave functions, charge densities and other scratch files. The spin density of Fig. 1(b) is in
`figures/data/mag_fe6cu8.npy` (electrons per bohr³).

## Regenerating the numbers, tables and figures

From the top folder:

```
python qe_split_test/analyse.py fe6cu8 fe45cu8                      # splitting on each segment
python qe_relax_split/analyse_relaxed.py pcmn_fix pna21_fix p212121_fix pcmn pna21
python qe_checks/collect.py                                         # convergence, orders, pressures
python qe_checks/scan_u.py                                          # Table I, dependence on U
python qe_checks/collect_distortion.py                              # distortion toward Pna2_1 at four settings of U
python qe_hse/collect_hse.py                                        # Table S5
python qe_proj/analyse_proj.py                                      # orbital character of the split bands
python qe_soc/collect_soc.py                                        # Table III
python qe_soc/analyse_soc_bands.py                                  # splitting with spin-orbit coupling
python qe_phonons/collect_phonons.py                                # phonon frequencies
python analysis/pathcheck.py                                        # nodal planes on the published band paths
python analysis/neutron1974.py                                      # Table S6
python manuscript/make_si_tables.py                                 # Tables S1 and S4
python figures/relaxed_figures.py                                   # Fig. 2 (figures/fig_bands_fix)
python figures/bands_figure.py                                      # Fig. S1 (figures/fig_bands)
python manuscript/figures/make_ms_figures.py                        # Figs. 1, 3, S1, S2
python manuscript/figures/soc_bands_figure.py                       # Fig. 4
```

The final figure files are not included; the scripts above write them. The structure images (`figures/mirror.png`, `manuscript/figures/r_*.png`) are included, so OVITO is needed only to render them
again (`figures/render_ovito.py`, `manuscript/figures/render_ms.py`).

The 47 reflections in `analysis/neutron1974.py` were transcribed from Table 4 of Wintenberger *et al.*, Phys. Status Solidi A 26,
147 (1974), https://doi.org/10.1002/pssa.2210260113. Please cite that work when using them.

## License

Creative Commons Attribution 4.0 International (CC BY 4.0). Please cite the article and this record when using the data.
