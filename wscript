import os

def options(opt):
    opt.load(['compiler_cxx','gnu_dirs','boost','gmp','cxx14','trilinos'])

def configure(conf):
    if not 'CXX' in os.environ or os.environ['CXX']=='g++' or os.environ['CXX']=='icpc':
        conf.environ['CXX']='mpicxx'

    conf.load(['compiler_cxx','gnu_dirs','boost','gmp','cxx14','trilinos'])
    conf.check_boost(lib='system filesystem')

def build(bld):
    default_flags=['-Wall', '-Wextra', '-O3', '-Wno-deprecated']
    # default_flags=['-Wall', '-Wextra', '-g', '-Wno-deprecated']
    use_packages=['BOOST','gmp','cxx14','trilinos']
    
    # Main executable
    bld.program(source=['src/mn_deriv_set.cxx',
                        'src/write_rc_table/write_rc_table.cxx',
                        'src/write_rc_table/compute_blocks/compute_blocks.cxx',
                        'src/write_rc_table/compute_blocks/restore_r_delta/restore_r_delta.cxx',
                        'src/write_rc_table/compute_blocks/restore_r_delta/r_delta_matrices.cxx',
                        'src/write_rc_table/compute_blocks/cb_recurse/h_infinity.cxx',
                        'src/write_rc_table/compute_blocks/cb_recurse/cb_recurse.cxx',
                        'src/write_rc_table/compute_blocks/cb_recurse/r_matrices/r_matrices.cxx',
                        'src/write_rc_table/compute_blocks/cb_recurse/r_matrices/r_matrix.cxx',
                        'src/write_rc_table/shift_blocks/cb_poles.cxx',
                        'src/write_rc_table/shift_blocks/shift_fraction.cxx'],
                target='scalar_blocks',
                cxxflags=default_flags,
                use=use_packages
                )
                
                        
    
