# Cosmology (COS1109) - Course Portfolio

English | [Español](README.es.md)

Coursework for **COS1109 (Cosmology)**, School of Physics, Faculty of Natural Sciences and Mathematics, University of El Salvador (Universidad de El Salvador), second semester of 2026, taught by Dr. Raúl Henríquez Ortiz. Main textbook: Dodelson & Schmidt, *Modern Cosmology* (2nd ed., Academic Press, 2020).

The repository gathers the three assignments and three midterm exams of the course, as submitted, together with worked lecture notes on the Boltzmann equation. It covers the **thermal history of the Universe, linear growth of structure, Boltzmann equations with CLASS, cosmological perturbation theory and inflation**, plus a field measurement of the atmospheric muon rate at two altitudes. Every long derivation has an independent numerical or symbolic check that can be run with one command.

All of it is individual work by [jofavalle](https://github.com/jofavalle), except the third assignment, a group project. Course materials (notebooks, reports and code comments) are in Spanish, the language of instruction.

## Contents

| Work | Topic | Main results |
|---|---|---|
| [Assignment 1](tareas/tarea-1-historia-termica/) | Thermal history, from the relativistic plasma to primordial nucleosynthesis (16 exercises) | COBE/FIRAS spectrum fitted with *T* = 2.7250 K (χ²/dof = 1.17); neutrino decoupling at 1.49 MeV; helium mass fraction *Y*ₚ = 0.244 |
| [Midterm 1](parciales/parcial-1-crecimiento-de-perturbaciones/) | Linear growth of matter perturbations in ΛCDM and Einstein-de Sitter | Growth suppressed to 0.710 of the Einstein-de Sitter value; growth rate *f*(1) = 0.528; acceleration starts at *z* = 0.63; age 13.71 Gyr |
| [Assignment 2](tareas/tarea-2-fondo-y-boltzmann-class/) | Background cosmology and Boltzmann equations, solved in Python and compared with CLASS | *H*(*z*) equal to CLASS to 7 parts in 10¹⁶; sound horizon 144.55 Mpc; acoustic scale ℓ_A = 302.0 |
| [Midterm 2](parciales/parcial-2-geometria-sector-escalar/) | Geometry of the scalar sector: Christoffel symbols and Ricci tensor to first order, by hand | *R*ᵢⱼ in conformal Newtonian gauge, checked with SymPy (27 tests) |
| [Assignment 3](tareas/tarea-3-muones-atmosfericos-icd-2026/) (group) | Atmospheric muon rate at two altitudes with a CosmicWatch-type detector, presented at the International Cosmic Day 2026 | Rate ratio 0.828 ± 0.004 (stat) ± 0.038 (syst) across 603 ± 28 m, with an analysis of why a single detector cannot settle the time-dilation test |
| [Midterm 3](parciales/parcial-3-inflacion-natural/) | Natural inflation against Planck 2018 and BICEP/Keck 2018, including the exact Mukhanov-Sasaki spectrum | Self-consistent solution with *f* = 8.95 *M*_P, *N* = 59.1 and *r* = 0.090, excluded by BICEP/Keck 2018 (*r* < 0.036) |
| [Lecture notes](apuntes/) | Boltzmann equation for photons (with Compton scattering and acoustic oscillations) and for cold dark matter | 53 steps and 67 numbered equations, with four numerical checks |

## Group assignment

Assignment 3 was carried out by three students:

| Student | GitHub user | Student ID |
|---|---|---|
| José Francisco Argueta Valle | [jofavalle](https://github.com/jofavalle) | AV18012 |
| César Elías Peña Aparicio | [cesarp03](https://github.com/cesarp03) | PA22006 |
| Andrés Alexander Rivera Zelaya | [aalexanderrz](https://github.com/aalexanderrz) | RZ22004 |

The raw data and a fuller analysis of the campaign are in [muon-flux-analysis](https://github.com/jofavalle/muon-flux-analysis).

## Repository structure

| Path | Contents |
|---|---|
| [tareas/](tareas/) | The three assignments |
| [parciales/](parciales/) | The three midterm exams: solutions, reports, code and problem statements |
| [apuntes/](apuntes/) | Lecture notes on the Boltzmann equation, in LaTeX, with their checks |
| [referencias/](referencias/) | Course syllabus |
| [verificar.py](verificar.py) | Runs every check and confirms that the notebooks are fully executed |

Each folder has a short README in Spanish with what was asked, the results and how to run it.

## Technical skills demonstrated

- **Cosmological perturbation theory:** first-order Christoffel symbols and Ricci tensor, moments of the Boltzmann equation, tight coupling, WKB solution of the photon-baryon oscillator.
- **Numerical methods:** ordinary differential equations with adaptive integrators, quadrature, root finding, least-squares fitting, convergence studies.
- **CLASS:** background, thermodynamics, perturbation transfer functions and CMB power spectra from its Python interface.
- **Symbolic computation:** independent verification of analytical derivations with SymPy, with negative controls that must fail.
- **Inflation:** slow-roll and exact background dynamics, Mukhanov-Sasaki equation, comparison with published posterior contours.
- **Experimental data analysis:** validation of raw detector files, dead-time correction, Poisson statistics, statistical and systematic uncertainties.
- **Scientific writing:** reports and slides in LaTeX in which the computed results are loaded from files generated by the code.

## Running the code

Tested on Linux with Python 3.13 and the versions pinned in [requirements.txt](requirements.txt), which reproduce Google Colab as of October 2026. CLASS is compiled during the installation, so `gcc` and `make` are required. With [uv](https://docs.astral.sh/uv/):

```bash
uv venv --seed --python 3.13 .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python verificar.py        # about 15 seconds
.venv/bin/jupyter lab
```

`verificar.py` runs the six `comprobar_*.py` scripts in parallel and exits with code 1 if any check fails.

## License

- **Code** (the `.py` files and the code cells of the notebooks): [MIT License](LICENSE).
- **Everything else** (text, reports, slides and figures): [Creative Commons Attribution 4.0 International (CC BY 4.0)](LICENSES/CC-BY-4.0.txt).
- **Assignment 3** is under the same two licenses, with its three authors as [copyright holders](tareas/tarea-3-muones-atmosfericos-icd-2026/LICENSE).
- **Excluded**, because they belong to third parties and are included only as context, with attribution. This also applies where they appear inside the slides, reports and notebooks:
  - by the course instructor, Dr. Raúl Henríquez Ortiz: the `enunciado.pdf` files, the statement cells and template code of the notebooks, the [syllabus](referencias/programa_cos1109.pdf) and the photograph [placa_superior.jpeg](tareas/tarea-3-muones-atmosfericos-icd-2026/presentacion/figures/placa_superior.jpeg);
  - [axani2025_fig12.png](tareas/tarea-3-muones-atmosfericos-icd-2026/presentacion/figures/axani2025_fig12.png): figure 12 of Axani et al. (2025), [arXiv:2508.12111](https://arxiv.org/abs/2508.12111), CC BY-NC-ND 4.0;
  - [icd.png](tareas/tarea-3-muones-atmosfericos-icd-2026/presentacion/figures/icd.png): logo of the International Cosmic Day (DESY);
  - [firas_monopole_spec_v1.txt](tareas/tarea-1-historia-termica/firas_monopole_spec_v1.txt): COBE/FIRAS data, NASA/LAMBDA;
  - [contornos_planck.npz](parciales/parcial-3-inflacion-natural/datos/contornos_planck.npz): densities derived from the public chains of Planck 2018 and the data release of BICEP/Keck 2018.
