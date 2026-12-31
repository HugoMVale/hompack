project(
  'hompack',
  ['fortran', 'c'],
  version: '0.3.0',
  meson_version: '>=1.1',
  license: 'MIT AND LicenseRef-ACM-Software-License',
  default_options: [
  'buildtype=release',
  'fortran_std=none'
  ],
)

cc = meson.get_compiler('c')
fc = meson.get_compiler('fortran')
os = host_machine.system()

# Compiler flags
if fc.get_id() == 'gcc'
  add_project_arguments('-Wno-compare-reals', '-Wno-unused-dummy-argument', language: ['fortran'])
elif fc.get_id() == 'llvm-flang'
  add_project_arguments('', language: ['fortran'])
else
  warning('Compiler is @0@. If the build fails, try using the GCC compiler.'.format(fc.get_id()))
endif

# BLAS
blas_option = get_option('blas_option')
blas_dep = disabler()
blas_source = files()
ref_blas_lapack_sources = files(
  'external/blas/daxpy.f',
  'external/blas/dcopy.f',
  'external/blas/ddot.f',
  'external/blas/dgemm.f',
  'external/blas/dgemv.f',
  'external/blas/dger.f',
  'external/blas/dnrm2.f90',
  'external/blas/dscal.f',
  'external/blas/dswap.f',
  'external/blas/dtpmv.f',
  'external/blas/dtpsv.f',
  'external/blas/dtrmm.f',
  'external/blas/dtrsv.f',
  'external/blas/idamax.f',
  'external/blas/lsame.f',
  'external/lapack/dgeqpf.f',
  'external/lapack/dgeqr2.f',
  'external/lapack/dgeqrf.f',
  'external/lapack/disnan.f',
  'external/lapack/dlacpy.f',
  'external/lapack/dlaic1.f',
  'external/lapack/dlaisnan.f',
  'external/lapack/dlamch.f',
  'external/lapack/dlapy2.f',
  'external/lapack/dlarf.f',
  'external/lapack/dlarf1f.f',
  'external/lapack/dlarfb.f',
  'external/lapack/dlarfg.f',
  'external/lapack/dlarft.f',
  'external/lapack/dorg2r.f',
  'external/lapack/dorgqr.f',
  'external/lapack/dorm2r.f',
  'external/lapack/dormqr.f',
  'external/lapack/ieeeck.f',
  'external/lapack/iladlc.f',
  'external/lapack/iladlr.f',
  'external/lapack/ilaenv.f',
  'external/lapack/iparmq.f',
  'external/lapack/xerbla.f',
)

if blas_option == 'refblas'
  message('`Reference BLAS` selected.')
  blas_source = ref_blas_lapack_sources

elif blas_option == 'openblas'
  message('`OpenBLAS` selected.')
  blas_dep = dependency('openblas', required: false)
  if not blas_dep.found()
    blas_dep = fc.find_library('openblas', required: false)
  endif
  if not blas_dep.found()
    error('OpenBLAS library not found. Install OpenBLAS or select another BLAS option.')
  endif

elif blas_option == 'auto'
  message('`Auto` BLAS selection enabled.')
  
  if os == 'darwin'
    blas_dep = dependency('appleframeworks', modules: ['Accelerate'], required: false)
    if blas_dep.found()
      message('Using Apple Accelerate framework (BLAS/LAPACK).')
    endif
  endif
  
  if not blas_dep.found()
    foreach lib : ['openblas']
      blas_dep = dependency(lib, required: false)
      if not blas_dep.found()
        blas_dep = fc.find_library(lib, required: false)
      endif
      if blas_dep.found()
        message('Detected BLAS library: @0@'.format(lib))
        break
      endif
    endforeach
  endif

  if not blas_dep.found()
    warning('No BLAS library detected. Falling back to reference BLAS.')
    blas_source = ref_blas_lapack_sources
  endif

else
  error('Invalid BLAS option: @0@'.format(blas_option))
endif

# The license of the vendored BLAS and LAPACK routines must accompany them
if blas_source.length() > 0
  install_data(
    'external/LICENSE',
    install_dir: get_option('datadir') / 'licenses' / 'hompack',
    rename: 'LICENSE-BLAS-LAPACK',
  )
endif

# Sources
hompack_source = files(
  'src/hompack_kinds.f90',
  'src/hompack_blas_interfaces.f90',
  'src/hompack_lapack_interfaces.f90',
  'src/hompack_status_codes.f90',
  'src/hompack_problem.f90',
  'src/hompack_homotopy.f90',
  'src/hompack_sparse_matrix.f90',
  'src/hompack_ordering.f90',
  'src/hompack_sparse_lu.f90',
  'src/hompack_ilu.f90',
  'src/hompack_gmres.f90',
  'src/hompack_linearization.f90',
  'src/hompack_sparse_linearization.f90',
  'src/hompack_numerics.f90',
  'src/hompack_qr_factorization.f90',
  'src/hompack_solver.f90',
  'src/hompack_ode.f90',
  'src/hompack_capi.f90',
  'src/hompack_predictor_corrector.f90',
  'src/hompack_normal_flow.f90',
  'src/hompack_ode_tracker.f90',
  'src/hompack_augmented.f90',
  'src/hompack_nf.f90',
  'src/hompack_df.f90',
  'src/hompack_qf.f90',
  'src/hompack_ns.f90',
  'src/hompack_ds.f90',
  'src/hompack_qs.f90',
  'src/hompack_nf_capi.f90',
  'src/hompack_df_capi.f90',
  'src/hompack_qf_capi.f90',
  'src/hompack_ns_capi.f90',
  'src/hompack_ds_capi.f90',
  'src/hompack_qs_capi.f90',
  'src/hompack.f90',
)

all_sources = hompack_source + blas_source

# Windows exports every symbol of a DLL, unless told otherwise. The vendored BLAS and LAPACK
# routines are built as a separate static library, whose symbols the linker keeps private.
export_args = []
export_files = []
ref_blas_link = []
if get_option('build_shared') and os == 'windows' and blas_source.length() > 0
  ref_blas_link = static_library('hompack_refblas', blas_source)
  all_sources = hompack_source
  export_args = ['-Wl,--exclude-libs,ALL']
endif


# Library
alls_deps = []
if blas_dep.found()
  alls_deps += blas_dep
endif

if get_option('build_shared')
  # Export only the public symbols, so that the vendored BLAS and LAPACK routines do not
  # leak into the symbol namespace of a host process, where they could replace the routines
  # of another BLAS. macOS two-level namespaces resolve symbols per library, but macOS gets
  # the same list for a smaller public surface. Windows is handled above.
  export_dir = meson.project_source_root() / 'export'
  if os in ['linux', 'freebsd', 'netbsd', 'openbsd', 'dragonfly']
    export_args = ['-Wl,--version-script=' + export_dir / 'hompack.map']
    export_files = files('export/hompack.map')
  elif os == 'darwin'
    export_args = ['-Wl,-exported_symbols_list,' + export_dir / 'hompack.exports']
    export_files = files('export/hompack.exports')
  endif

  hompack_lib = shared_library(
    meson.project_name(),
    sources: all_sources,
    dependencies: alls_deps,
    link_args: export_args,
    link_with: ref_blas_link,
    link_depends: export_files,
    install: true
  )
else
  hompack_lib = static_library(
    meson.project_name(),
    sources: all_sources,
    dependencies: alls_deps,
    install: true
  )
endif

incdir = include_directories('c/include')
install_headers('c/include/hompack/hompack.h', subdir: 'hompack')
install_data(
  'LICENSE',
  'LICENSE-ACM',
  install_dir: get_option('datadir') / 'licenses' / 'hompack',
)

# Fortran modules, next to the C header
python_install = find_program('python3', 'python', required: false)
if python_install.found()
  meson.add_install_script(
    python_install,
    files('scripts/install_modules.py'),
    hompack_lib.full_path() + '.p',
    get_option('includedir') / 'hompack',
  )
else
  warning('Python not found: the Fortran module files will not be installed.')
endif
hompack_dep = declare_dependency(
  include_directories: [incdir],
  link_with: [hompack_lib]
)

# Examples
if get_option('build_examples')
  subdir('example')
  subdir('c/example')
endif

# Tests
if get_option('build_tests')
  foreach method : ['df', 'nf', 'qf', 'ds', 'ns', 'qs']
    test(
      'test_@0@_capi.c'.format(method),
      executable(
        'test-@0@-capi'.format(method),
        sources: ['c/test/test_@0@_capi.c'.format(method)],
        include_directories: incdir,
        dependencies: cc.find_library('m', required: false),
        link_with: hompack_lib,
      ),
      suite: 'unit',
      workdir: meson.project_source_root(),
    )
  endforeach

  # Concurrent use of the solvers
  threads_dep = dependency('threads', required: false)
  if threads_dep.found() and cc.has_header('pthread.h')
    test(
      'test_threads.c',
      executable(
        'test-threads',
        sources: ['c/test/test_threads.c'],
        include_directories: incdir,
        dependencies: [threads_dep, cc.find_library('m', required: false)],
        link_with: hompack_lib,
      ),
      suite: 'unit',
      workdir: meson.project_source_root(),
    )
  endif

  subdir('test')

  # The shared library must not export anything but HOMPACK's own symbols
  python = find_program('python3', 'python', required: false)
  nm = find_program('nm', required: false)
  objdump = find_program('objdump', 'x86_64-w64-mingw32-objdump', required: false)
  export_tool = os == 'windows' ? objdump : nm
  if get_option('build_shared') and python.found() and export_tool.found() and os in ['linux', 'darwin', 'windows']
    test(
      'exports',
      python,
      args: [files('export/check_exports.py'), hompack_lib, export_tool.full_path()],
      suite: 'unit',
    )
  endif
endif
