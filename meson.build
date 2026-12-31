project('featom', 'fortran', 'c',
        version:'0.1.0',
       default_options: ['wrap_mode=default',
                         'warning_level=3'])

# Add compiler options
_args = [] # Extra arguments
_deps = [] # Dependencies
_linkto = [] # All the sub-libraries
_incdirs = [] # All the includes

fc = meson.get_compiler('fortran')
# radial_slater_integral_k uses a Kahan compensated sum (a*b*d - c).
# gfortran -O3 contracts that to FMA unless -ffp-contract=off is set.
_fp_contract = fc.get_supported_arguments(['-ffp-contract=off'])
add_project_arguments(_fp_contract, language: 'fortran')

# Platform detection
host_system = host_machine.system()
is_windows = host_system == 'windows'
is_mingw = is_windows and fc.get_id() == 'gcc'

cpu_family = host_machine.cpu_family()

if is_mingw
  # For mingw-w64, don't use LTO
  add_project_arguments('-fno-use-linker-plugin', language: ['fortran'])
endif

# --------------------- Dependencies
mkldep = dependency('mkl-dynamic-lp64-seq', required: false)
if not mkldep.found()
    blas = dependency('blas', required: false)
    lapack = dependency('lapack', required: true)
    _deps += [lapack]
    if blas.found()
        _deps += [blas]
    endif
else
    _deps += [mkldep]
endif

# rgsafemath >= 0.8.0. A system install wins; otherwise the wrap in
# subprojects/ is built with these options.
_rg_dep = dependency('rgsafemath', version: '>=0.8.0', required: false)
_rg_f90_dep = dependency('rgsafemath_f90', version: '>=0.8.0', required: false)
if not _rg_dep.found() or not _rg_f90_dep.found()
    _rg_sp = subproject('rgsafemath',
        default_options: ['build_tests=false',
                          'build_fortran=true',
                          'with_highway=disabled',
                          'with_par=false',
                          'werror=false'],
        required: true)
    _rg_dep = _rg_sp.get_variable('rgsafemath_dep')
    _rg_f90_dep = _rg_sp.get_variable('rgsafemath_f90_dep')
endif
if not _rg_dep.version().version_compare('>=0.8.0')
    error('rgsafemath >= 0.8.0 required, got ' + _rg_dep.version())
endif
_gjp_opts = ['fcoarray=single']
_gjp_dep = dependency('gaussjacobiquad', version: '>=0.5.1',
    default_options: _gjp_opts, required: false)
if not _gjp_dep.found()
    _gjp_sp = subproject('gaussjacobiquad',
        default_options: _gjp_opts,
        required: true)
    _gjp_dep = _gjp_sp.get_variable('gaussjacobiquad_dep')
endif
if not _gjp_dep.version().version_compare('>=0.5.1')
    error('gaussjacobiquad >= 0.5.1 required, got ' + _gjp_dep.version())
endif
_deps += [_rg_dep, _rg_f90_dep, _gjp_dep]

# --------------------- Library
subdir('src') # defines featom_dep
_deps += [featom_dep]

# --------------------- Executable apps
if get_option('with_app')
  subdir('app')
endif

# ------------------------ Tests

if get_option('with_tests') and not is_windows
test_array = [#
  ['CoulombDirac', 'testCoulombDirac', 'test_coulomb_dirac.f90'],
  ['CoulombSchroed', 'testCoulombSchroed', 'test_coulomb_schroed.f90'],
  ['DftDirac', 'testDftDirac', 'test_dft_dirac.f90'],
  ['DftSchroed', 'testDftSchroed', 'test_dft_schroed.f90'],
  ['HarmonicSchroed', 'testHarmonicSchroed', 'test_harmonic_schroed.f90'],
  ['HarmonicDirac', 'testHarmonicDirac', 'test_harmonic_dirac.f90'],
  ['DftDiracFast', 'testDftDiracFast', 'test_dft_dirac_fast.f90'],
  ['DftSchroedFast', 'testDftSchroedFast', 'test_dft_schroed_fast.f90'],
  ['DftSchroedCation', 'testDftSchroedCation', 'test_dft_schroed_cation.f90'],
  ['HFSchroedFast', 'testHFSchroedFast', 'test_hf_schroed.f90'],
  ['XC', 'testXC', 'test_xc.f90'],
  ['PoissonGreen', 'testPoissonGreen', 'test_poisson_green.f90'],
  ['HighOrderQuadrature', 'testHighOrderQuadrature', 'test_high_order_quadrature.f90'],
  ['FeBarycentric', 'testFeBarycentric', 'test_fe_barycentric.f90'],
  ['BandWarmSolvers', 'testBandWarmSolvers', 'test_band_warm_solvers.f90'],
             ]
# meson test runs these concurrently. CI links the pthread OpenBLAS
# (libopenblas-dev), which starts one thread per core in every process,
# so the pools oversubscribe the runner. One thread per test.
test_env = ['OMP_NUM_THREADS=1', 'OPENBLAS_NUM_THREADS=1']
foreach test : test_array
  test(test.get(0),
       executable(test.get(1),
          sources : ['test/'+test.get(2)],
          dependencies : _deps,
          link_with : _linkto,
          cpp_args : _args,
          include_directories: _incdirs,
                 ),
       env: test_env,
      )
endforeach
endif
