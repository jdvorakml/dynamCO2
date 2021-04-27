#!/usr/bin/python3

# =========================================================================
# Run CO2 dynamics program
# =========================================================================
import os
import sys
import argparse
import shutil
import subprocess
import resource
import aux_run

# HOME directory
HOME = os.path.expanduser('~')
# path to dynamCO2_executable
EXE_PATH = os.path.join(HOME, 'projects/CO2/dynamics/dynamCO2/release_build/dynamCO2_exe')


def get_cmd_args():
    '''
     Parse command line arguments
      1) give path to configuration file
           -f "path"
      2) number of OpenMP threads
           -n number
    '''

    description = 'Run CO2 dynamics.'
    parser = argparse.ArgumentParser(prog='run_CO2', 
            description=description)

    default_config = 'config.dt'
    parser.add_argument('-f', '--file', type=str, default=default_config,
            help='config file to process (default: ' + default_config + ')')

    default_nthreads = 1
    parser.add_argument('-n', '--nthreads', type=int, default=default_nthreads,
            help='number of OpenMP threads (default: ' + str(default_nthreads)
            + ')')

    args = parser.parse_args()
    configfile = args.file
    nthreads = args.nthreads

    return configfile, nthreads


def main():

    print('=' * 79)
    print(' ' * 30, 'CO2 run')
    print('=' * 79)

    path_option = 'absolute'

    # parse cmd line arguments
    configfile, nthreads = get_cmd_args()

    # create run directory
    calc_dir, values = aux_run.create_dirs(configfile, path_option)

    # copy config to output_dir/dirname/
    print('Copying file "{}" to directory "{}"'.format(configfile, calc_dir))
    shutil.copy2(configfile, calc_dir)

    # print info about the run
    print()
    print('-' * 50)
    print('Dynamics parameters')
    print('calc_dir = ', calc_dir)

    p1 = ['model', 'model_variant', 'sym', 'method', 'use_dbi_prec', 'tol']
    p2 = ['emin', 'emax', 'ne', 'ns', 'nt', 'nb',]

    for key in p1:
        print(key, ' = ', values[key])

    print()
    for key in p2:
        print(key, ' = ', values[key])

    print()
    print('nthreads = ', nthreads)
    print('-' * 50)
    print()
    input('Press Enter to run the job...')
    print()


    # set stack size unlimited
    print('Setting unlimited stack size')
    resource.setrlimit(resource.RLIMIT_STACK, (resource.RLIM_INFINITY, 
        resource.RLIM_INFINITY))

    # set number of OpenMP threads
    print('Setting number of OpenMP threads to ' + str(nthreads))
    my_env = os.environ
    my_env['OMP_NUM_THREADS'] = str(nthreads)

    # run dynamCO2_exe
    print('Running dynamCO2_exe')
    cwd = calc_dir 
    log = 'main_log.txt'
    command = EXE_PATH + ' ' + configfile + ' > ' + log + ' 2>&1'
    p = subprocess.Popen(command, shell=True, cwd=cwd, env=my_env)

    print('#' * 79)


if __name__ == '__main__':

    main()

