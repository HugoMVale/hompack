m_dep = cc.find_library('m', required: false)

foreach name : ['df_curve_track', 'nf_zero_find', 'qf_fixed_point', 'ns_zero_find']
  executable(
    '@0@_c'.format(name),
    sources: ['@0@.c'.format(name)],
    dependencies: [hompack_dep, m_dep],
  )
endforeach
