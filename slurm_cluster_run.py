#!/usr/bin/python3

# =========================================================================
# Run CO2 dynamics program - SLURM cluster version
# =========================================================================
import os
import sys
import argparse
import shutil
import subprocess
import aux_run

# HOME directory
HOME = os.path.expanduser('~')
# path to job script
JOB_SCRIPT_NAME = 'job_CO2_slurm.sh'
JOB_PATH = os.path.join(HOME, 'projects/CO2/dynamCO2', JOB_SCRIPT_NAME)

def get_cmd_args():
    '''
     Parse command line arguments
      1) give path to configuration file
           -f "path"
      2) number of OpenMP threads
           -n number
      3) memory requirement
           -m memory
      4) time requirement
           -t time
    '''

    description = 'Run CO2 dynamics.'
    parser = argparse.ArgumentParser(prog='slurm_cluster_run_CO2', 
            description=description)

    default_config = 'config.dt'
    parser.add_argument('-f', '--file', type=str, default=default_config,
            help='config file to process (default: ' + default_config + ')')

    default_nthreads = 1
    parser.add_argument('-n', '--nthreads', type=int, default=default_nthreads,
            help='number of OpenMP threads (default: ' + str(default_nthreads)
            + ')')

    default_mem = '2g'
    parser.add_argument('-m', '--mem', type=str, default=default_mem,
            help='memory requirement (default: ' + default_mem + ')')

    default_time = '24:00:00'
    parser.add_argument('-t', '--time', type=str, default=default_time,
            help='time requirement (default: ' + default_time + ')')

    args = parser.parse_args()
    configfile = args.file
    nthreads = args.nthreads
    mem = args.mem
    time = args.time

    return configfile, nthreads, mem, time


def main():

    print('=' * 79)
    print(' ' * 25, 'CO2 run - SLURM cluster')
    print('=' * 79)

    path_option = 'absolute'

    # parse cmd line arguments
    configfile, nthreads, mem, time = get_cmd_args()

    # create run directory
    calc_dir, values = aux_run.create_dirs(configfile, path_option)

    # copy config to output_dir/dirname/
    print('Copying file "{}" to directory "{}"'.format(configfile, calc_dir))
    shutil.copy2(configfile, calc_dir)

    # copy config to output_dir/dirname/
    print('Copying file "{}" to directory "{}"'.format(JOB_PATH, calc_dir))
    shutil.copy2(JOB_PATH, calc_dir)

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
    print('mem = ', mem)
    print('time = ', time)
    print('-' * 50)
    print()
    input('Press Enter to submit the job...')
    print()

    # submit the job
    print('Submiting the CO2 dynamics job...')
    cwd = calc_dir 

    command = 'sbatch --time=' + time + ' '
    command += '--mem=' + mem + ' '
    command += '--cpus-per-task=' + str(nthreads) + ' '
    command += JOB_SCRIPT_NAME
    p = subprocess.Popen(command, shell=True, cwd=cwd)
    
    print('#' * 79)

if __name__ == '__main__':

    main()

