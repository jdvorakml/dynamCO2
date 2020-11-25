import os
import numpy as np

phys_h0 = 27.2113961

def get_vib_state_string(ns, nt, nb, lb):
    '''
    Return string '(ns,nt,nb,lb)'.
    '''
    s = '(' + str(ns) + ',' + str(nt) + ',' + str(nb) + ',' + str(lb) + ')'
    return s


def get_vib_state_number(vib_string):
    '''
    Return tuple of numbers (ns, nt, nb, lb) obtained from
    from string '(ns,nt,nb,lb)'.
    '''
    a = np.array(vib_string[1:-1].split(','), dtype=int)
    return tuple(a)
   


def read_tmatrix_file(filename):
    '''
    Read file with T-matrix data for one initial eletron energy and for
    all accessible final vibrational states. 
    Return initial electron energy and dictionary containing T-matrices, 
    keys are final vib states (strings), items are tuples containing 
    electron loss energy and T-matrix as 4x4 complex matrix.

    Example:
        ele_in, data = read_tmatrix_file(filename)
        data['(1,2,1,-1)'] = (eloss, tmat)
    '''

    # read data for one final vibrational state
    # 1) read final vib state
    # 2) read eloss
    # 3) read Tmatrix - 4x4 complex matrix
    def read_one_tmat():
        # read final vibrational state
        line = f.readline()
        vib_state = tuple(np.array(line.strip().split(), dtype=int))
        # read electron energy loss
        line = f.readline()
        eloss = float(line.strip())
        # read tmat
        tmat = np.zeros((4,4), dtype=complex)
        for j in range(4):
            line = f.readline()
            row = np.array(line.strip().split(), dtype=float)
            tmat[j,:] = row[0::2] + 1j * row[1::2]
        f.readline()
        
        key = get_vib_state_string(*vib_state)
        data[key] = (eloss, tmat)

    f = open(filename, 'r')

    # read comments
    for i in range(7):
        f.readline()
    # read initial electron energy
    line = f.readline()
    ele_in = float(line.strip())
    #print(ele_in)

    for i in range(3):
        f.readline()

    # read number of final vib states
    line = f.readline()
    nf = int(line.strip())
    #print(nf)

    for i in range(9):
        f.readline()

    data = {}

    for n in range(nf):
        read_one_tmat()

    #print()
    #print(data)
    f.close()

    return ele_in, data


def calc_integral_cross_sections(settings):
    '''
    Calculate integral cross sections for electron energies
    from emin to emax (number of energies = ne) and for all
    final vibrational state accessible at emax.

    Integral VE cross section for vib_i --> vib_f
    sigma(e) = 2*pi**3 / e * \sum_{i,j=1}^4 |T_ij|^2
    '''

    emin = settings['emin'] # in eV
    emax = settings['emax'] # in eV
    ne = settings['ne']
    tmat_dir = settings['tmat_dir']

    # vector of initial electron energies
    energies = np.zeros(ne, dtype=float)
    # cross sections
    cs = {}
    # dict of electron energy losses
    elosses = {}

    # first get all final states for the highest energy
    tmat_file = 'tmat.ei' + str('%0.4f' % emax) + 'eV.dt'
    tmat_file = os.path.join(tmat_dir, tmat_file)
    e, data = read_tmatrix_file(tmat_file)
    print('nf = ', len(data))
    for key in data.keys():
        cs[key] = np.zeros_like(energies)
        elosses[key] = data[key][0]

    # cycle over initial energies
    for ie in range(1, ne+1):
        # initial electron energy
        ele_in = emin + (ie - 1) * (emax - emin) / (ne - 1)
        energies[ie-1] = ele_in
        # 2*pi**3/ele_in
        prefactor = 2 * np.pi**3 / ele_in * phys_h0

        # name of T-matrix file
        tmat_file = 'tmat.ei' + str('%0.4f' % ele_in) + 'eV.dt'
        tmat_file = os.path.join(tmat_dir, tmat_file)

        e_in, data = read_tmatrix_file(tmat_file)
        # cycle over final vib states
        for key in data.keys():
            if key not in cs.keys():
                print('calc_integral_cross_sections: ERROR - all keys should
                        already be in cs dict!!!')

            tmat = data[key][1]
            # calculate \sum_{i,j=1}^4 |T_ij|^2 = trace(T^*T * T), where
            #  T^*T is hermitian conjugate of T
            hlp = np.trace(np.dot(np.conjugate(np.transpose(tmat)), tmat))
            # cross section for energy ele_in
            cs[key][ie-1] = prefactor * hlp.real




def main_integral_cs():

    settings = {}
    settings['emin'] = 0.01 # in eV
    settings['emax'] = 1.0  # in eV
    settings['ne'] = 500
    settings['tmat_dir'] = '../results/energies_0.01eV-500-1.0eV.30-20-60/tmatrix'
    

    calc_integral_cross_sections(settings)




if __name__ == '__main__':

    np.set_printoptions(precision=4, linewidth=120)

    #s = get_vib_state_string(2,4,3,-1)
    #ele_in, data = read_tmatrix_file('./tmat.ei1.0000eV.dt')
    main_integral_cs()

