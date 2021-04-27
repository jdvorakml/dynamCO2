# =========================================================================
# Auxiliary functions for run scripts
# =========================================================================
import os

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


def create_dirs(configfile, path_option):
    '''
    Read configuration file and create run directory based on 
    parameter values.
    '''

    print('Reading configuration file "{}"'.format(configfile))

    with open(configfile, 'r') as f:
        lines = f.readlines()

        values = {}

        # read info about loop over initial electron energies
        emin = float(lines[7].strip())
        emax = float(lines[9].strip())
        ne = int(lines[11].strip())
        model_name = lines[18].strip()
        model_variant = lines[20].strip()
        ns = int(lines[23].strip())
        nt = int(lines[25].strip())
        nb = int(lines[27].strip())
        sym = lines[31].strip()
        method = lines[36].strip()
        use_dbi_prec = lines[38].strip()
        tol = float(lines[40].strip())
        ctol = '%.2e' % tol
        # should be wave function saved?
        save_wf = lines[49].strip()
        # main output dir
        output_dir = lines[51].strip()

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


