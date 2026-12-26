test_common_sources = files(
	'common/test_assertions.f90',
	'common/test_callbacks.f90',
	'common/test_conformance.f90',
	'common/test_problems.f90',
	'common/test_sparse_callbacks.f90',
	'common/test_sparse_problems.f90',
	'common/test_status_assertions.f90',
)

tests = [
	'test_core.f90',
	'test_df.f90',
	'test_ds.f90',
	'test_gmres.f90',
	'test_ilu.f90',
	'test_nf.f90',
	'test_ns.f90',
	'test_ode.f90',
	'test_predictor_corrector.f90',
	'test_qf.f90',
	'test_qr_factorization.f90',
	'test_qs.f90',
	'test_sparse_lu.f90',
	'test_sparse_matrix.f90',
	'test_sparse_reference.f90',
]

foreach t : tests
  test(
    t,
    executable(
      'test-@0@'.format(t.replace('.f90', '')),
      sources: test_common_sources + [t],
      link_with: hompack_lib,
    ),
    suite: 'unit',
    workdir: meson.project_source_root(),
  )
endforeach
