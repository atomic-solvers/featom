<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="images/featom-logo-dark.svg">
    <img alt="featom" src="images/featom-logo-light.svg" width="440" height="112"/>
  </picture>
</p>

# featom: Finite Element Solvers for Atomic Structure Calculations

This library implements accurate and efficient radial Schrödinger and Dirac
finite element solvers. The formulation admits general potentials and meshes:
uniform, exponential, or other. Additionally, a squared Hamiltonian approach has
been used for the Dirac equation, which eliminates spurious states.

## Article

Detailed description of methods, convergence studies and implementation details
may be found in the following article:

> Čertík, Ondřej, et al. High-Order Finite Element Method for Atomic Structure Calculations. Computer Physics Communications, Volume 297, 2024, ISSN 0010-4655. https://www.sciencedirect.com/science/article/pii/S001046552300396X, https://arxiv.org/abs/2307.05856.

## Accuracy

With the provided meshes, the solvers (both Schrödinger and Dirac) can converge
to at least 1e-8 Ha accuracy (with double precision of approximately 16
significant digits) for all eigenvalues and total DFT energies for all atoms up
to uranium (Z=92).

The converged nonrelativistic and relativistic results agree with
[dftatom](https://github.com/certik/dftatom) to
1e-8 Ha accuracy, and with the NIST benchmarks to the stated accuracy of those
benchmarks (2e-6 Ha in eigenvalues and 1e-6 Ha in total energies).

See the [NIST atomic reference data](https://www.nist.gov/pml/atomic-reference-data-electronic-structure-calculations) for the benchmark values.

The accuracy is on par with [dftatom](https://github.com/certik/dftatom/) and
uses significantly less computationally expensive routines.

## Compilation

The library builds with [fpm](https://fpm.fortran-lang.org/) or Meson.
`with_tests` and `with_app` are off unless requested.
Meson's default build type is debug; pass `--buildtype=release` for production runs.
fpm's default profile is debug; pass `--profile=release` the same way.

`conv` takes three integers:

```fortran
! <study_type>
!       0: error as p is varied
!       1: error as rmax is varied
!       2: error as Ne is varied
!
! <equation>
!       0: Schroedinger
!       1: Dirac
!
! For <study_type>
!       0, 1: 3rd parameter = Ne (number of elements)
!       2   : 3rd parameter = p  (polynomial order)
```

### Dependencies

```bash
micromamba create -f environment.yml
micromamba activate fe
```

That environment provides gfortran, OpenBLAS, LAPACKE, fpm, Meson, Ninja, rustc, Doxygen, and Graphviz.
rustc is required to build rgsafemath.

### Meson

pkg-config is checked first for `rgsafemath`, `rgsafemath_f90`, and `gaussjacobiquad`, at the versions required in `meson.build`.
If `rgsafemath` or `rgsafemath_f90` is missing, Meson builds `subprojects/rgsafemath.wrap`. If `gaussjacobiquad` is missing, it builds `subprojects/gaussjacobiquad.wrap`.

```bash
meson setup bbdir --buildtype=release -Dwith_tests=true -Dwith_app=true
meson compile -C bbdir
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 meson test -C bbdir
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 ./bbdir/app/conv 0 0 5
```

`meson test` sets one OpenBLAS thread per process. The same variables are needed when a test binary is run by hand, because the pthread OpenBLAS build otherwise starts one thread per core.

### fpm

fpm fetches GaussJacobiQuad from the git tag in `fpm.toml`.
rgsafemath is not an fpm dependency. `fpm.toml` lists `rgsafemath` and `rgsafemath_ffi` as external modules and links `rgsafemath_f90`, `rgsafemath`, `lapack`, `blas`, `pthread`, `dl`, and `m`.
Build rgsafemath with the wrap's Meson options (`-Dbuild_tests=false -Dbuild_fortran=true -Dwith_highway=disabled -Dwith_par=false -Dwerror=false`), then point fpm at that module file and the two archives.
`-fcoarray=single` is required: GaussJacobiQuad is a single-image coarray library.

```bash
fpm build --profile=release \
  --flag "-I${RG_MOD_DIR} -fcoarray=single -ffp-contract=off" \
  --link-flag "-L${RG_F90_DIR} -L${RG_LIB_DIR} -Wl,-rpath,${RG_LIB_DIR}"
fpm test --profile=release \
  --flag "-I${RG_MOD_DIR} -fcoarray=single -ffp-contract=off" \
  --link-flag "-L${RG_F90_DIR} -L${RG_LIB_DIR} -Wl,-rpath,${RG_LIB_DIR}"
fpm run --profile=release \
  --flag "-I${RG_MOD_DIR} -fcoarray=single -ffp-contract=off" \
  --link-flag "-L${RG_F90_DIR} -L${RG_LIB_DIR} -Wl,-rpath,${RG_LIB_DIR}" \
  conv -- 0 0 5
```

`RG_MOD_DIR` contains `rgsafemath.mod`. `RG_F90_DIR` contains `librgsafemath_f90.a`. `RG_LIB_DIR` contains `librgsafemath.a`.

## Testing

Eleven tests. The Meson name and the executable:

```text
CoulombDirac           testCoulombDirac
CoulombSchroed         testCoulombSchroed
DftDirac               testDftDirac
DftSchroed             testDftSchroed
HarmonicSchroed        testHarmonicSchroed
HarmonicDirac          testHarmonicDirac
DftDiracFast           testDftDiracFast
DftSchroedFast         testDftSchroedFast
DftSchroedCation       testDftSchroedCation
HFSchroedFast          testHFSchroedFast
HighOrderQuadrature    testHighOrderQuadrature
```

`fpm test` runs the same programs. One Meson binary is `./bbdir/testDftDirac`.

## Documentation

The [Fortran reference](https://atomic-solvers.github.io/featom/) includes
the source listings and a search box. To build a local copy with
[Doxygen](https://www.doxygen.nl/index.html) and
[doxyYoda](https://github.com/HaoZeke/doxyYoda) v0.3.1, run the following
command from the project directory.

```bash
bash scripts/mkdoxydoc.sh
```


## License

This program is MIT licensed, see the LICENSE file for details.
