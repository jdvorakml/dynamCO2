#!/usr/bin/python3

# =========================================================================
# Create directories for dynamCO2 program
# =========================================================================
import os
import sys
import argparse
import shutil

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



if __name__ == '__main__':

    # parse command line arguments
    #  1) give path to configuration file
    #       -f "path"
    #  2) return relative path
    #       -r
    description = 'Process configuration file of dynamCO2 and create'
    description += ' directories.'
    parser = argparse.ArgumentParser(prog='create_dirs', 
            description=description)

    default_config = 'config.dt'
    default_path_option = 'absolute'
    parser.add_argument('-f', '--file', type=str, default=default_config,
            help='config file to process (default: ' + default_config + ')')

    parser.add_argument('-r', '--relative', action='store_true',
            help='output relative path')

    args = parser.parse_args()
    configfile = args.file
    use_rel = args.relative

    if use_rel:
        path_option = 'relative'
    else:
        path_option = 'absolute'

    print('=' * 79)
    print('Create directories for dynamCO2')
    print('=' * 79)

    print('Reading configuration file "{}"'.format(configfile))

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

        # replace calc_dir in config file by the actual path
        lines[51] = calc_dir + '\n'

    with open(configfile, 'w') as f:
        f.writelines("%s" % c for c in lines)

    # copy config to output_dir/dirname/
    print('Copying file "{}" to directory "{}"'.format(configfile, calc_dir))
    shutil.copy2(configfile, calc_dir)

    print('#' * 79)
