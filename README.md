# Many-Body Theory Mastery

A complete, free, interactive course on many-body theory with one question at its centre: **how do you calculate the self-energy, in every scenario?**

**Open the course: https://gokaran-shukla.github.io/many-body-course/**

- **36 modules in 8 parts**: the tools, self-energies one by one, electrons and bosons, strong correlation, response and non-equilibrium, fields and flows, computing, magnets and topological matter
- **The Self-Energy Atlas**: 28 scenarios on one page, each with its diagram, formula, range of validity and a line of code. Leads, impurities, alloys, Hartree–Fock, second Born, GW, T-matrix, spin fluctuations, vertex corrections, phonons, polarons, superconductors, Kondo, DMFT, clusters, Hubbard I, heavy electrons, one dimension, bias, pulses, condensates
- **Built on sixteen standard books** (Mattuck, Mahan, Abrikosov–Gor'kov–Dzyaloshinski, Fetter–Walecka, Bruus–Flensberg, Coleman, Altland–Simons, Stefanucci–van Leeuwen, Martin–Reining–Ceperley, Economou, Pines–Nozières, Kadanoff–Baym, Negele–Orland, Auerbach, Fradkin, Wen). All 239 chapters are mapped to lessons, and every module compares what the books say
- 134 quizzes, 72 auto-graded Python exercises, 33 interactive simulations, Feynman diagrams throughout
- After every module a project with a complete program, its real output and a line-by-line explanation: GW for the electron gas, FLEX, Eliashberg equations, a numerical renormalisation group, DMFT of the Mott transition, cluster perturbation theory, Kadanoff–Baym dynamics, inelastic NEGF transport, maximum entropy, a continuous-time Monte Carlo solver and more, checked against exact results wherever they exist
- For beginners: plain-words openings, a glossary in the page, a first-reading mode and one-page summaries

Python runs in your browser. Nothing to install.

## The course library

[`assets/mb.py`](assets/mb.py) contains short functions for Matsubara transforms, Kramers–Kronig, Padé continuation, exact diagonalisation and the Hubbard dimer. It needs only NumPy.

## Build and test

```bash
cd tools && npm ci && cd ..       # KaTeX for the formulas
pip install markdown pygments numpy scipy
python3 tools/build.py            # writes docs/
python3 tools/check.py            # runs every program and exercise
```

How to write modules and Feynman diagrams: [`tools/AUTHORING.md`](tools/AUTHORING.md).

## About the books

Text, programs and exercises are original. The map to the books is based on their published tables of contents. Nothing is copied from them, and they remain worth reading.

## Author and licence

Gokaran Shukla · [ORCID 0000-0001-9332-3332](https://orcid.org/0000-0001-9332-3332) · gokaran.shukla@gmail.com

Text and figures: CC BY 4.0. Code: MIT.
