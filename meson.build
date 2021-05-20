project('dynamCO2', 'fortran')

# -----------------------------------------------------------------------------
# compile project
# -----------------------------------------------------------------------------
# name of executable
projectexe = 'dynamCO2_exe'
libname = 'dynamCO2'
fermi_tmats_exe = 'fermi_tmats_exe'

# compiler flags for debug and release builds
debug_flags = []
release_flags = []
if meson.get_compiler('fortran').get_id() == 'gcc'
    debug_flags = [
        '-Wall',
        '-Wextra',
        '-Wconversion',
        '-Wmaybe-uninitialized',
        '-Wuninitialized',
        '-g',
        '-pg',
        '-no-pie',
        '-fbacktrace',
        '-fbounds-check',
        '-ffpe-trap=zero,overflow,underflow',
        '-fimplicit-none',
        '-fcheck=all',
        '-fopenmp',
        ]
    release_flags = [
#        '-O3',
#        '-g',
        '-Ofast',
        '-ffast-math',
        '-march=native',
        '-funroll-loops',
        '-flto',
        '-fopenmp',
        ]
endif


# flags for linking
my_depend = []
# use_mkl option in meson_options.txt file
# can be changed by
#    meson configure -Duse_mkl=true
if get_option('use_mkl')

    message('Using MKL')
    link_flags = ['-fopenmp',
                  '-L${MKLROOT}/lib/intel64',
                  '-Wl,--no-as-needed',
                  '-lmkl_gf_lp64',
                  '-lmkl_gnu_thread',
                  '-lmkl_core',
                  '-lgomp',
                  '-lpthread',
                  '-lm',
                  '-ldl',
                  ]
else

    message('Using LAPACK')
    link_flags = ['-fopenmp']
    lapack = meson.get_compiler('fortran').find_library('lapack')
    my_depend += lapack

endif

if get_option('buildtype').startswith('debug')
    extra_flags = debug_flags
endif
if get_option('buildtype').startswith('release')
    extra_flags = release_flags
endif

# paths
src_dir = join_paths(meson.current_source_dir(), 'src')
bin_dir = join_paths(meson.current_source_dir(), 'bin')
inc_dir = join_paths(meson.current_source_dir(), 'include')
lib_dir = join_paths(meson.current_source_dir(), 'lib')
test_src_dir = join_paths(meson.current_source_dir(), 'unit_tests')

# main fortran file
main = [join_paths(src_dir, 'main.f90')]
main_fermi_tmats = [join_paths(src_dir, 'main_fermi_tmats.f90')]

# fortran modules
fsrcs = [
        'basis.f90',
        'calc.f90',
        'config_def.f90',
        'dynam.f90',
        'eigenphase.f90',
        'envir.f90',
        'emh0_operator.f90',
        'emh0_operator_x_repr.f90',
        'fermi_tmats.f90',
        'fermi_tmats_config.f90',
        'f_operator.f90',
        'fpotential.f90',
        'fpotential_x_repr.f90',
        'general.f90',
        'hamiltonian.f90',
        'hd_operator.f90',
        'hd_operator_x_repr.f90',
        'iter_methods.f90',
        'lho.f90',
        'lho_operators.f90',
        'model_params.f90',
        'model_typedef.f90',
        'plot_wf.f90',
        'preconditioning.f90',
        'psi_operators.f90',
        'restricted_emh0_operator.f90',
        'restricted_f_operator.f90',
        'restricted_hamiltonian.f90',
        'restricted_hd_operator.f90',
        'typedef.f90',
        'vde.f90',
        'vde_x_repr.f90',
        'wf_tools.f90',
        ]

modules = []
foreach file: fsrcs
    modules += join_paths(src_dir, file)
endforeach

# names of fortran test modules without .f90
test_modules = [
        'test_basis',
        'test_config_def',
        'test_dynam',
        'test_eigenphase',
        'test_emh0_operator',
        'test_fermi_tmats',
        'test_f_operator',
        'test_fpotential',
        'test_general',
        'test_hamiltonian',
        'test_hd_operator',        
        'test_iter_methods',
        'test_lho',
        'test_lho_operators',
        'test_model_params',
        'test_plot_wf',
        'test_preconditioning',
        'test_psi_operators',
        'test_restricted_emh0_operator',
        'test_restricted_f_operator',
        'test_restricted_hamiltonian',
        'test_restricted_hd_operator',
        'test_vde',
        'test_wf_tools',
        ]


# compile shared library
mylib = shared_library(libname,
        sources: modules,
        install: true,
        install_dir: lib_dir,
        fortran_args: extra_flags,
        link_args: link_flags,
        dependencies: my_depend,
       )

# make executable
executable(projectexe, 
        sources : main,
        link_with: mylib,
        install: true,
        install_dir: bin_dir,
        fortran_args: extra_flags,
        link_args: link_flags,
        dependencies: my_depend,
        )

# make executable for fermi tmats
executable(fermi_tmats_exe, 
        sources : main_fermi_tmats,
        link_with: mylib,
        install: true,
        install_dir: bin_dir,
        fortran_args: extra_flags,
        link_args: link_flags,
        dependencies: my_depend,
        )


# install fortran *.mod files to inc_dir
# *.mod files are in directory where shared library mylib
# is located (in build dir)
# copy everything not just *.mod files
lib_build_dir = meson.current_build_dir()/'lib' + libname + '.so.p'

install_subdir(lib_build_dir,
        install_dir: inc_dir,
        strip_directory: true,
        )
#modfiles = []
## from source files remove .f90 and add .mod
#foreach file: fsrcs
#    modfiles += lib_build_dir / file.split('.')[0] + '.mod'
#endforeach
##message(modfiles)
# ============================================================================

# -----------------------------------------------------------------------------
# unit test - using zofu, see https://github.com/acroucher/zofu.git
# -----------------------------------------------------------------------------
# add zofu dependence

# zofu files are in ~/.local/bin/, ~/.local/lib/, ~/.local/include/
# import filesystem module
fs = import('fs')
home = fs.expanduser('~')
zofu_inc = join_paths(home, '.local/include')

zofu = meson.get_compiler('fortran').find_library('zofu', required: false)
zofu_driver = find_program('zofu-driver', required: false)
test_depend = my_depend + [zofu]

# compile test only if there is zofu installed
if zofu.found() and zofu_driver.found()
    
    # for cycle over all tests
    foreach name : test_modules
        test_src = join_paths(test_src_dir, name + '.f90')
        driver_name = name + '_driver.f90'
        # create so-called driver for the test using zofu-driver
        # drive - fortran program which calls corresponding project and test modules
        test_driver = configure_file(
                output: driver_name,
                command: [zofu_driver, test_src, driver_name])
    
        # create executable for the test
        exename = name + '_exe'
        test_exe = executable(exename,
                [test_driver, test_src],
                link_with: mylib,
                dependencies: test_depend,
                include_directories: zofu_inc,
                fortran_args: extra_flags,
               )
    
        test(exename, test_exe, timeout: 200)
    
    endforeach
endif
# =============================================================================
