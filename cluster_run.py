#!/usr/bin/python3

# =========================================================================
# Run CO2 dynamics program - cluster version
# =========================================================================
import os
import sys
import argparse
import shutil
import subprocess

# HOME directory
HOME = os.path.expanduser('~')
# path to job script
JOB_SCRIPT_NAME = 'job_CO2.sh'
JOB_PATH = os.path.join(HOME, 'projects/CO2/dynamCO2', JOB_SCRIPT_NAME)


def create_dir_if_not_exist(dirname, path='absolute'):

    if not os.path.exists(dirname):
        os.mkdir(dirname)
        print('Creating directory "{}"...' .format(dirname))
    else:
        print('Directory "{}" already exists.'.format(dirname))
      
    if path == 'absolute':
        return os.path.abspath(dirname)
    elif path == 'relative':
        return dirname
    else:
        print('create_dir_if_not_exist: Uknown path option!')


def create_new_dir(dirname, path='absolute'):

    if not os.path.exists(dirname):
        os.mkdir(dirname)
        print('Creating directory "{}"...'.format(dirname))
        if path == 'absolute':
            return os.path.abspath(dirname)
        elif path == 'relative':
            return dirname
        else:
            print('create_new_dir: Uknown path option!')

    else:
        i = 1
        while True:
            i += 1
            new_dirname = dirname + '_' + str(i)
            if os.path.exists(new_dirname):
                continue
            else:
                os.mkdir(new_dirname)
                print('Directory "{}" already exists.'.format(dirname))
                print('Creating instead directory "{}"...'.format(new_dirname))
                if path == 'absolute':
                    return os.path.abspath(new_dirname)
                elif path == 'relative':
                    return new_dirname
                else:
                    print('create_new_dir: Uknown path option!')


def get_cmd_args():
    '''
     Parse command line arguments
      1) give path to configuration file
           -f "path"
      2) number of OpenMP threads
           -n number
      3) memory requirement
           -m memory
    '''

    description = 'Run CO2 dynamics.'
    parser = argparse.ArgumentParser(prog='run_local', 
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

    args = parser.parse_args()
    configfile = args.file
    nthreads = args.nthreads
    mem = args.mem

    return configfile, nthreads, mem


def create_dirs(configfile, path_option):
    '''
    Read configuration file and create run directory based on 
    parameter values.
    '''

    print('Reading configuration file "{}"'.format(configfile))

    values = {}

    with open(configfile, 'r') as f:
        lines = f.readlines()

        # read info about loop over initial electron energies
        emin = float(lines[7].strip())
        emax = float(lines[9].strip())
        ne = int(lines[11].strip())
        model_name = lines[16].strip()
        model_variant = lines[18].strip()
        ns = int(lines[21].strip())
        nt = int(lines[23].strip())
        nb = int(lines[25].strip())
        sym = lines[29].strip()
        method = lines[34].strip()
        use_dbi_prec = lines[36].strip()
        tol = float(lines[38].strip())
        ctol = '%.2e' % tol
        # should be wave function saved?
        save_wf = lines[47].strip()
        # main output dir
        output_dir = lines[49].strip()

        # create directory name 
        #  "run_$MODEL_NAME.$MODEL_VARIANT.$EMINeV-$NE-$EMAXeV.$NS-$NT-$NB"
        # if tol != 1.00e-6, then add ".$TOL"
        # if sym != all, then add ".$SYM"
        dirname = 'run_' + model_name + '.' + model_variant + '.'
        dirname += str(round(emin, 4)) + 'eV-'
        dirname += str(ne) + '-' + str(round(emax, 4)) + 'eV.'
        dirname += str(ns) + '-' + str(nt) + '-' + str(nb)

        if method != 'cocg':
            dirname += '.' + method
        if use_dbi_prec == 'T':
            dirname += '.dbi_prec'
        if ctol != '1.00e-06':
            dirname += '.' + ctol
        if sym != 'all':
            dirname += '.' + sym

        output_dir = create_dir_if_not_exist(output_dir, path=path_option)
        # mkdir output_dir/dirname
        calc_dir = os.path.join(output_dir, dirname)
        calc_dir = create_new_dir(calc_dir, path=path_option)
        # mkdir output_dir/dirname/tmatrix
        tmat_dir = create_dir_if_not_exist(os.path.join(calc_dir, 'tmatrix'), 
                path=path_option)

        if save_wf == 'T':
            # mkdir output_dir/dirname/wf
            wf_dir = create_dir_if_not_exist(os.path.join(calc_dir, 'wf'), 
                    path=path_option)

        values['emin'] = emin
        values['emax'] = emax
        values['ne'] = ne
        values['model'] = model_name
        values['model_variant'] = model_variant
        values['ns'] = ns
        values['nt'] = nt
        values['nb'] = nb
        values['sym'] = sym
        values['method'] = method
        values['use_dbi_prec'] = use_dbi_prec
        values['tol'] = tol

    return calc_dir, values


def main():

    print('=' * 79)
    print(' ' * 30, 'CO2 run')
    print('=' * 79)

    path_option = 'absolute'

    # parse cmd line arguments
    configfile, nthreads, mem = get_cmd_args()

    # create run directory
    calc_dir, values = create_dirs(configfile, path_option)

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
    print('-' * 50)
    print()
    input('Press Enter to submit the job...')
    print()

    # submit the job
    print('Submiting the CO2 dynamics job...')
    cwd = calc_dir 
    command = 'qsub -l nodes=1:new:ppn=' + str(nthreads) + ' -l mem=' + mem + ' '
    command += JOB_SCRIPT_NAME
    p = subprocess.Popen(command, shell=True, cwd=cwd)
    
    print('#' * 79)

if __name__ == '__main__':

    main()

