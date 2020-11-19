import os
import sys
import shutil

def create_dir_if_not_exist(dirname):

    if not os.path.exists(dirname):
        os.mkdir(dirname)
        print('Creating directory "{}"...' .format(dirname))
    else:
        print('Directory "{}" already exists.'.format(dirname))
       
    return os.path.abspath(dirname)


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
                return os.path.abspath(new_dirname)


if __name__ == '__main__':

    configfile = sys.argv[1]
    print('configfile = ', configfile)

    with open(configfile, 'r') as f:
        lines = f.readlines()

        emin = float(lines[7].strip())
        emax = float(lines[9].strip())
        ne = int(lines[11].strip())

        dirname = 'ele_' + str(round(emin, 4)) + 'eV_'
        dirname += str(round(emax, 4)) + 'eV_' + str(ne)

        save_wf = lines[39].strip()
        output_dir = lines[41].strip()
        calc_dir = lines[43].strip()

        output_dir = create_dir_if_not_exist(output_dir)
        calc_dir = os.path.join(output_dir, dirname)
        calc_dir = create_new_dir(calc_dir)
        tmat_dir = create_dir_if_not_exist(os.path.join(calc_dir, 'tmatrix'))
        if save_wf == 'T':
            wf_dir = create_dir_if_not_exist(os.path.join(calc_dir, 'wf'))

        lines[43] = calc_dir + '\n'

    with open(configfile, 'w') as f:
        f.writelines("%s" % c for c in lines)

    shutil.copy2(configfile, calc_dir)





