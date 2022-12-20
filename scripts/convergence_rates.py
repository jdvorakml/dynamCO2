import sys
import os

HOME = os.path.expanduser('~')
py_dir = os.path.join(HOME, 'projects/python_scripts')
if os.path.exists(py_dir):
    sys.path.append(py_dir)

import glob
import numpy as np
import fnmatch
import fdtools


def read_log_file(filename):

    tenergy = []
    niter = []
    time = []

    with open(filename, 'r') as f:

        lines = f.readlines()
        for i, line in enumerate(lines):
            if 'tot_energy = ' in line:
                tenergy.append(float(line.split()[-2]))

                linep = lines[i+1]
                niter.append(int(linep.split()[-1]))
                linep2 = lines[i+2]
                time.append(float(linep2.split()[-2]))

    return tenergy, niter, time


def gather_data(logfiles, output_filename, substact_E0=None):

    energies = []
    niters = []
    times = []
    for logfile in logfiles:
        penergies, pniters, ptimes = read_log_file(logfile)
        energies += penergies
        niters += pniters
        times += ptimes

    energies = np.array(energies)
    niters = np.array(niters)
    times = np.array(times)

    inds = energies.argsort()

    energies = energies[inds]
    niters = niters[inds]
    times = times[inds]

    if substact_E0 is not None:
        energies -= substact_E0

    header = 'energy (eV), number of iterations, time (s)'
    np.savetxt(output_filename, np.column_stack((energies, niters, times)), header=header)

    return energies, niters, times



def main():

    logfile = './logs/log_thread0.txt'

#    logs = glob.glob('./logs/log_thread*.txt')

    #output_filename = 'cocg_full_run.dt'
    output_filename = 'cocr_no_prec.dt'
    E0 = 0.374347

    #logs = glob.glob('/home/jdvorak/projects/CO2/results/model3/full/tmatrices/*/log_thread*.txt')
    logs = glob.glob('./logs/cocr_no_prec/log_thread*.txt')

    print(logs)

    gather_data(logs, output_filename, substact_E0=E0)


if __name__ == '__main__':

    main()

