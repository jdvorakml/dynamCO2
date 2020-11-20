# =========================================================================
# Create directory for dynamCO2 program
# =========================================================================
import os
import sys
import shutil

def create_dir_if_not_exist(dirname):

    if not os.path.exists(dirname):
        os.mkdir(dirname)
        print('Creating directory "{}"...' .format(dirname))
    else:
        print('Directory "{}" already exists.'.format(dirname))
       
    #return os.path.abspath(dirname)
    return dirname


def create_new_dir(dirname):

    if not os.path.exists(dirname):
        os.mkdir(dirname)
        print('Creating directory "{}"...'.format(dirname))
        return os.path.abspath(dirname)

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
                #return os.path.abspath(new_dirname)
                return new_dirname


if __name__ == '__main__':

    print('=' * 79)
    print('Create directories for dynamCO2')
    print('=' * 79)
    n = len(sys.argv)
    if n < 2:
        print('No path to config file is given...')
        print('Assuming default path - "config.dt"')
        configfile = 'config.dt'
    else:
        # command line argument = path to config file
        configfile = sys.argv[1]


    print('Reading configuration file "{}"'.format(configfile))

    with open(configfile, 'r') as f:
        lines = f.readlines()

        # read info about loop over initial electron energies
        emin = float(lines[7].strip())
        emax = float(lines[9].strip())
        ne = int(lines[11].strip())

        # create directory name "energies_emineV_emaxeV_nene"
        dirname = 'energies_' + str(round(emin, 4)) + 'eV_'
        dirname += str(round(emax, 4)) + 'eV_ne' + str(ne)

        # should be wave function saved?
        save_wf = lines[39].strip()
        # main output dir
        output_dir = lines[41].strip()

        output_dir = create_dir_if_not_exist(output_dir)
        # mkdir output_dir/dirname
        calc_dir = os.path.join(output_dir, dirname)
        calc_dir = create_new_dir(calc_dir)
        # mkdir output_dir/dirname/tmatrix
        tmat_dir = create_dir_if_not_exist(os.path.join(calc_dir, 'tmatrix'))

        if save_wf == 'T':
            # mkdir output_dir/dirname/wf
            wf_dir = create_dir_if_not_exist(os.path.join(calc_dir, 'wf'))

        # replace calc_dir in config file by the actual path
        lines[43] = calc_dir + '\n'

    with open(configfile, 'w') as f:
        f.writelines("%s" % c for c in lines)

    # copy config to output_dir/dirname/
    print('Copying file "{}" to directory "{}"'.format(configfile, calc_dir))
    shutil.copy2(configfile, calc_dir)

    print('#' * 79)




