project('dynamCO2', 'fortran')

# -----------------------------------------------------------------------------
# compile project
# -----------------------------------------------------------------------------

# compiler flags
debug_flags = []
release_flags = []
fast_flags = []
if meson.get_compiler('fortran').get_id() == 'gcc'
    debug_flags = [
        '-Wall',
        '-Wextra',
        '-Wconversion',
        '-g',
        '-pg',
        '-no-pie',
        '-fbacktrace',
        '-fbounds-check',
        '-ffpe-trap=zero,overflow,underflow',
        '-fimplicit-none',
        '-fcheck=all'
        ]
    release_flags = [
        '-O3',
        ]
    fast_flags = [
        '-0fast',
        '-ffast-math',
        '-march-native',
        '-funroll-loops',
        ]
endif

if get_option('buildtype').startswith('debug')
    extra_flags = debug_flags
endif

if get_option('buildtype').startswith('release')
    extra_flags = release_flags
endif
#add_global_arguments(fflags, language : 'fortran')

# name of executable
projectexe = 'dynamCO2.exe'

# paths
src_dir = join_paths(meson.current_source_dir(), 'src')
bin_dir = join_paths(meson.current_source_dir(), 'bin')
inc_dir = join_paths(meson.current_source_dir(), 'include')
lib_dir = join_paths(meson.current_source_dir(), 'lib')
test_src_dir = join_paths(meson.current_source_dir(), 'unit_tests')

# paths to third party libraries
#bin_thirdparty_dir = join_paths(meson.current_source_dir(), 'thirdparty/bin')
#inc_thirdparty_dir = join_paths(meson.current_source_dir(), 'thirdparty/include')
#lib_thirdparty_dir = join_paths(meson.current_source_dir(), 'thirdparty/lib')
#incdir = include_directories('thirdparty/include')

# main fortran file
#main = [join_paths(src_dir, 'main.f90')]

# fortran modules
fsrcs = [
        'envir.f90',
        'main.f90',
        ]

modules = []
foreach file: fsrcs
    modules += join_paths(src_dir, file)
endforeach

## find cfgio library
#cfgio = meson.get_compiler('fortran').find_library('cfgio', dirs: lib_thirdparty_dir)
#
## compile shared library for nrm
#libnrm = shared_library('nrm',
#        sources: modules,
#        dependencies: cfgio,
#        include_directories: incdir,
#        install: true,
#        install_dir: lib_dir,
#        )
#
## make executable
#executable(projectexe, 
#        sources : main,
#        link_with: libnrm,
#        dependencies: cfgio,
#        include_directories: incdir,
#        install: true,
#        install_dir: bin_dir,
#        )

# make executable
executable(projectexe, 
        sources : modules,
        install: true,
        install_dir: bin_dir,
        fortran_args: extra_flags,
        )


# install .mod files to inc_dir
# NB this is a temporary measure until Meson gets specific functionality for
# intalling Fortran module
#fobjs = []
#foreach file: fsrcs
#  fobjs += '@0@.o'.format('_'.join(file.split('/')))
#endforeach
#message(fobjs)
#
#install_subdir(meson.current_build_dir()/'@0@@sha'.format(meson.project_name()),
#             install_dir: inc_dir,
#             strip_directory: true,
#             exclude_files: fobjs)
# ============================================================================

# -----------------------------------------------------------------------------
# unit test - using zofu, see https://github.com/acroucher/zofu.git
# -----------------------------------------------------------------------------
# add zofu dependence
 
# this does not work - cannot find zofu
#zofu = dependency('zofu', required: true)

## find zofu 
#zofu = meson.get_compiler('fortran').find_library('zofu', dirs: lib_thirdparty_dir)
#zofu_driver = find_program('zofu-driver', dirs: bin_thirdparty_dir)
#
## directory with unit tests
## names of fortran test modules without .f90
#test_modules = ['test_stringtools', 'test_vib', 'test_vopt']
#
## for cycle over all tests
#foreach name : test_modules
#    test_src = join_paths(test_src_dir, name + '.f90')
#    driver_name = name + '_driver.f90'
#    # create so-called driver for the test using zofu-driver
#    # drive - fortran program which calls corresponding project and test modules
#    test_driver = configure_file(
#            output: driver_name,
#            command: [zofu_driver, test_src, driver_name])
#
#    # create executable for the test
#    exename = name + '_exe'
#    test_exe = executable(exename,
#            [test_driver, test_src],
#            link_with: libnrm,
#            dependencies: [zofu, cfgio],
#            include_directories: incdir)
#
#    test(exename, test_exe, timeout: 60)
#
#endforeach
# =============================================================================
