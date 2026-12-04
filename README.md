# Ellipsoidal Toolbox (ET) 3.0

*Dedicated to the memory of Alexander Borisovich Kurzhanski (1939–2025),
whose ellipsoidal calculus is the foundation of this toolbox.*

Ellipsoidal Toolbox (ET) is a MATLAB toolbox for **ellipsoidal calculus** and
**reachability analysis** of linear systems. It provides:

- operations on ellipsoids: affine maps, projections, distances, containment
  and intersection tests;
- external and internal ellipsoidal approximations of geometric (Minkowski)
  sums and differences, and of intersections of ellipsoids with ellipsoids,
  hyperplanes, halfspaces and polytopes;
- forward and backward reach sets of continuous- and discrete-time,
  possibly time-varying, linear systems, also with disturbances, with cuts,
  projections, refinement and plotting in 2D and 3D.

**Authors:** Francesco Giannini, Alex A. Kurzhanskiy.
Version 3.0 is a revised and extended version of the Ellipsoidal Toolbox
originally developed by Alex A. Kurzhanskiy and Pravin Varaiya at UC Berkeley.

## Requirements

- MATLAB (tested on R2024a).
- [YALMIP](https://yalmip.github.io/) and an SDP solver, for example
  [SeDuMi](https://github.com/SQLP/SeDuMi): required by the functions based on
  semidefinite programming.
- [MPT 3](https://www.mpt3.org/): optional, for `polytope` and `Polyhedron` objects.

These packages are not included and must be installed separately.

## Installation

1. Download this repository or clone it:
   ```
   git clone https://github.com/francescogiannini97/Ellipsoidal_Toolbox.git
   ```
2. In MATLAB, go to the toolbox folder and run
   ```matlab
   install
   ```
   or, from any folder, `run('<path-to-toolbox>/install.m')`.
   The installer adds the toolbox folders to the MATLAB path and reports, for
   YALMIP, SeDuMi and MPT 3, whether each was found.
3. Run `savepath` to make the installation permanent.

## Quick start

```matlab
E1 = ellipsoid([0; 0], eye(2));
E2 = ellipsoid([0.4; 1], [0.9 0.2; 0.2 0.1]);
L  = [1; 1];
EA = minksum_ea([E1 E2], L);   % external approximation of E1 + E2 along L
IA = minksum_ia([E1 E2], L);   % internal approximation
plot(E1, 'b', E2, 'g'); hold on; plot(EA, 'r', IA, 'm');
```
Demos: `ell_demo1` (ellipsoids), `ell_demo2` (plotting), `ell_demo3` (reachability).

## Documentation

The manual is [`doc/ET_manual.pdf`](doc/ET_manual.pdf). It covers the theory
(ellipsoidal calculus, reachability), the installation and the function
reference, with worked examples.


## What's new in 3.0

- Runs on recent MATLAB releases with current YALMIP, SeDuMi and MPT 3
  (`Polyhedron` objects supported).
- Single options file (`ellOptions_fun.m`) instead of a global variable;
  accurate ODE tolerances by default, with an optional speed-up setting.
- New installer.
- Many bug fixes.
- Revised manual with new examples.


## License

See [`COPYRIGHT.txt`](COPYRIGHT.txt). The original notices of UC Berkeley and of
Moscow State University (Ellipsoidal Toolbox 2.x) are retained there.

## How to cite

If you use ET in your work, please cite:

```bibtex
@misc{ET3,
  author       = {Giannini, Francesco and Kurzhanskiy, Alex A.},
  title        = {Ellipsoidal Toolbox ({ET}) 3.0},
  year         = {2026},
  howpublished = {\url{https://github.com/francescogiannini97/Ellipsoidal_Toolbox}}
}

@techreport{KurzhanskiyVaraiya2006,
  author      = {Kurzhanskiy, Alex A. and Varaiya, Pravin},
  title       = {Ellipsoidal Toolbox},
  institution = {EECS Department, University of California, Berkeley},
  number      = {UCB/EECS-2006-46},
  year        = {2006}
}
```
