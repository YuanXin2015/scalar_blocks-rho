import os

def options(opt):
    opt.load(['compiler_cxx','gnu_dirs','boost','gmp','cxx14','trilinos','eigen',
              'openmp'])

def configure(conf):
    if not conf.env.CXX:
        conf.env.CXX='mpicxx'

    conf.load(['compiler_cxx','gnu_dirs','boost','gmp','cxx14','trilinos','eigen',
               'openmp'])
    conf.check_boost(lib='system filesystem')

def build(bld):
    default_flags=['-Wall', '-Wextra', '-O3', '-Wno-deprecated']
    # default_flags=['-Wall', '-Wextra', '-g', '-Wno-deprecated']
    use_packages=['BOOST','gmp','cxx14','trilinos','eigen','openmp']
    
    # Main executable
    bld.program(source=['src/main.cxx',
                        'src/mn_deriv_set.cxx',
                        'src/write_rc_table/write_rc_table.cxx',
                        'src/write_rc_table/compute_blocks/compute_blocks.cxx',
                        'src/write_rc_table/compute_blocks/restore_r_delta/restore_r_delta.cxx',
                        'src/write_rc_table/compute_blocks/restore_r_delta/r_delta_matrices.cxx',
                        'src/write_rc_table/compute_blocks/cb_recurse/h_infinity.cxx',
                        'src/write_rc_table/compute_blocks/cb_recurse/cb_recurse.cxx',
                        'src/write_rc_table/compute_blocks/cb_recurse/update_residues.cxx',
                        'src/write_rc_table/compute_blocks/cb_recurse/r_matrices/r_matrices.cxx',
                        'src/write_rc_table/compute_blocks/cb_recurse/r_matrices/r_matrix.cxx',
                        'src/write_rc_table/shift_blocks/shift_blocks.cxx',
                        'src/write_rc_table/shift_blocks/cb_poles.cxx',
                        'src/write_rc_table/shift_blocks/shift_fraction.cxx',
                        'src/write_rc_table/shift_blocks/shift_poles.cxx',
                        'src/write_rc_table/shift_blocks/together_with_factors.cxx'],
                target='scalar_blocks',
                cxxflags=default_flags,
                use=use_packages
                )
                
                        
    
