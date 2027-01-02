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
cc = meson.get_compiler('c')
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
# Unified LP64 BLAS/LAPACK backend selection. auto prefers FlexiBLAS, then
# OpenBLAS, then Netlib lapack+blas, then MKL. Explicit values are strict
# and never fall back to a second BLAS implementation.
_blas_req = get_option('blas_backend')
_blas_backend = ''
_blas_deps = []

if _blas_req == 'flexiblas' or _blas_req == 'auto'
    _fb = dependency('flexiblas', required: false)
    if not _fb.found()
        _fb = cc.find_library('flexiblas', required: false)
    endif
    if _fb.found()
        _blas_deps = [_fb]
        _blas_backend = 'flexiblas'
    elif _blas_req == 'flexiblas'
        error('blas_backend=flexiblas requested, but libflexiblas was not found')
    endif
endif

if _blas_backend == '' and (_blas_req == 'openblas' or _blas_req == 'auto')
    _ob = dependency('openblas', required: false)
    if not _ob.found()
        _ob = cc.find_library('openblas', required: false)
    endif
    if _ob.found()
        _blas_deps = [_ob]
        _blas_backend = 'openblas'
    elif _blas_req == 'openblas'
        error('blas_backend=openblas requested, but libopenblas was not found')
    endif
endif

if _blas_backend == '' and (_blas_req == 'netlib' or _blas_req == 'auto')
    _lapack = dependency('lapack', required: false)
    _blas = dependency('blas', required: false)
    if _lapack.found()
        _blas_deps = [_lapack]
        if _blas.found()
            _blas_deps += _blas
        endif
        _blas_backend = 'netlib'
    else
        _lapack_lib = cc.find_library('lapack', required: false)
        if _lapack_lib.found()
            _blas_deps = [_lapack_lib]
            _blas_lib = cc.find_library('blas', required: false)
            if _blas_lib.found()
                _blas_deps += _blas_lib
            endif
            _blas_backend = 'netlib'
        elif _blas_req == 'netlib'
            error('blas_backend=netlib requested, but liblapack was not found')
        endif
    endif
endif

if _blas_backend == '' and (_blas_req == 'mkl' or _blas_req == 'auto')
    _mkl = dependency('mkl-dynamic-lp64-seq', required: false)
    if not _mkl.found()
        _mkl = dependency('mkl-sdl', required: false)
    endif
    if _mkl.found()
        _blas_deps = [_mkl]
        _blas_backend = 'mkl'
    elif _blas_req == 'mkl'
        error('blas_backend=mkl requested, but mkl-dynamic-lp64-seq/mkl-sdl was not found')
    endif
endif

if _blas_backend == ''
    error('No LP64 BLAS/LAPACK backend found (tried flexiblas, openblas, netlib, mkl)')
endif
_deps += _blas_deps

# rgsafemath >= 0.28.1. A system install wins; otherwise the wrap in
# subprojects/ is built with these options.
_rg_dep = dependency('rgsafemath', version: '>=0.28.1', required: false)
_rg_f90_dep = dependency('rgsafemath_f90', version: '>=0.28.1', required: false)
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
if not _rg_dep.version().version_compare('>=0.28.1')
    error('rgsafemath >= 0.28.1 required, got ' + _rg_dep.version())
endif
_gjp_opts = ['fcoarray=single']
_gjp_dep = dependency('gaussjacobiquad', version: '>=0.6.6',
    default_options: _gjp_opts, required: false)
if not _gjp_dep.found()
    _gjp_sp = subproject('gaussjacobiquad',
        default_options: _gjp_opts,
        required: true)
    _gjp_dep = _gjp_sp.get_variable('gaussjacobiquad_dep')
endif
if not _gjp_dep.version().version_compare('>=0.6.6')
    error('gaussjacobiquad >= 0.6.6 required, got ' + _gjp_dep.version())
endif
_deps += [_rg_dep, _rg_f90_dep, _gjp_dep]

summary({
    'BLAS backend': _blas_backend,
    'rgsafemath': _rg_dep.version(),
    'gaussjacobiquad': _gjp_dep.version(),
}, section: 'Dependencies')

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
  ['HFOccupation', 'testHFOccupation', 'test_hf_occupation.f90'],
  ['XC', 'testXC', 'test_xc.f90'],
  ['PoissonGreen', 'testPoissonGreen', 'test_poisson_green.f90'],
  ['HighOrderQuadrature', 'testHighOrderQuadrature', 'test_high_order_quadrature.f90'],
  ['FeBarycentric', 'testFeBarycentric', 'test_fe_barycentric.f90'],
  ['BandWarmSolvers', 'testBandWarmSolvers', 'test_band_warm_solvers.f90'],
             ]
# meson test runs these concurrently. CI links the pthread OpenBLAS
# (libopenblas-dev), which starts one thread per core in every process,
# so the pools oversubscribe the runner. One thread per test.
test_env = ['OMP_NUM_THREADS=1', 'OPENBLAS_NUM_THREADS=1', 'FLEXIBLAS_NUM_THREADS=1']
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
