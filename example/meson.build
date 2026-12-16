foreach name : ['df_curve_track', 'nf_zero_find', 'qf_fixed_point', 'ns_zero_find']
  executable(
    name,
    sources: ['@0@.f90'.format(name)],
    dependencies: [hompack_dep],
  )
endforeach
