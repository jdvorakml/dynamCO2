import sys
import os

if os.path.exists('/home/jdvorak'):
    sys.path.append('/home/jdvorak/projects/python_scripts')
if os.path.exists('/home/jdvor'):
    sys.path.append('/home/jdvor/projects/python_scripts')

import numpy as np
import scipy.interpolate
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
import fnmatch
import fdtools

phys_h0 = 27.2113961
phys_a0 = 0.52917706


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


def get_vib_state_save_string(vib_string):

    num = get_vib_state_number(vib_string)
    save_str = str(num[0]) + '.' + str(num[1]) + '.'
    save_str += str(num[2]) + '.' + str(num[3])

    return save_str


def determine_vib_state_sym(vib_string):
    '''
    Return symmetry of the vibrational state (ns,nt,nb,lb).
    ff nt even:
        lb = 0 ... Sigma_g
        lb = +-1 ... Pi_u
        lb = +-2 ... Delta_g
    if nt odd
        lb = 0 ... Sigma_u
        lb = +-1 ... Pi_g
        lb = +-2 ... Delta_u
    '''

    ns, nt, nb, lb = get_vib_state_number(vib_string)

    # nt even
    if nt % 2 == 0:
        if lb == 0:
            sym = 'Sigma_g'
        elif np.abs(lb) == 1:
            sym = 'Pi_u'
        elif np.abs(lb) == 2:
            sym = 'Delta_g'
        else:
            sym = 'other'
    # nt odd
    else:
        if lb == 0:
            sym = 'Sigma_u'
        elif np.abs(lb) == 1:
            sym = 'Pi_g'
        elif np.abs(lb) == 2:
            sym = 'Delta_u'
        else:
            sym = 'other'

    return sym # return string vib symmetry


def read_tmatrix_file(filename):
    '''
    Read file with T-matrix data for one initial electron energy and for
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

    try:
        f = open(filename, 'r')
    except IOError:
        f = open(filename + '_NO_CONVERGENCE', 'r')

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

    return ele_in, data # float, dict with vib states as keys of
                                                    # tuples (eloss, tmat)


def calc_integral_cross_sections(settings):
    '''
    Calculate integral cross sections for electron energies
    from emin to emax (number of energies = ne) and for all
    final vibrational state accessible at emax from T-matrices.

    Integral VE cross section for vib_i --> vib_f
    sigma(e) = 2*pi**3 / e * \sum_{i,j=1}^4 |T_ij|^2.

    The cross section can be decomposed to contributions of individual
    dynamics symmetries determined by the incoming electron. 
    sigma_j(e) = 2*pi**3 / e * \sum_{i=1}^4 |T_ij|^2 where column
    index j determines the symmetry of the incoming electron. 
    The full cross section is then
    sigma(e) = \sum_{j=1}^4 sigma_j(e).

    '''

    tmat_dir = settings['tmat_dir']
    output_dir = settings['output_dir']
    save_cs = settings['save_cs']

    print('-' * 79)
    print('Integral cross sections')
    print('-' * 79)

    # search for tmat files 
    print('T-matrix directory = {}'.format(tmat_dir))
    penergies = []
    for f in os.listdir(tmat_dir):
        if fnmatch.fnmatch(f, 'tmat.ei*eV.dt'):
            # extract initial electron energy from filename
            s = f.replace('eV.dt', '')
            e = s.replace('tmat.ei', '')
            penergies.append(float(e))

    # sort energies in ascending order
    penergies.sort()
    ne = len(penergies)
    emin = penergies[0]
    emax = penergies[-1]

    energies = np.zeros(ne, dtype=float)
    print('  number of T-matrix files = ', ne)
    print('  emin = ', emin, ' eV')
    print('  emax = ', emax, ' eV')

    # cross sections
    cs = {}
    cs['total'] = {}
    cs['p+'] = {}
    cs['s'] = {}
    cs['p-'] = {}
    cs['pz'] = {}
    sym_components = ['total', 'p+', 's', 'p-', 'pz']
    # dict of electron energy losses
    elosses = {}

    # first get all final states for the highest energy
    tmat_file = 'tmat.ei' + str('%0.4f' % emax) + 'eV.dt'
    tmat_file = os.path.join(tmat_dir, tmat_file)
    e, data = read_tmatrix_file(tmat_file)
    print('  number of final vib states = ', len(data))
    for key in data.keys():
        for esym in cs.keys():
            cs[esym][key] = np.zeros_like(energies)
        elosses[key] = data[key][0] * phys_h0 # in eV

    # manually add Fermi dyad
    for esym in cs.keys():
        cs[esym]['fermi_1'] = np.zeros_like(energies)
        cs[esym]['fermi_2'] = np.zeros_like(energies)

    try:
        elosses['fermi_1'] = elosses['(1,0,0,0)']
        elosses['fermi_2'] = elosses['(1,0,0,0)']
    except KeyError:
        elosses['fermi_1'] = elosses['(0,0,2,0)']
        elosses['fermi_2'] = elosses['(0,0,2,0)']

    # cycle over initial energies
    for ie in range(ne):

        pe = penergies[ie]

        # name of T-matrix file
        tmat_file = 'tmat.ei' + str('%0.4f' % pe) + 'eV.dt'
        tmat_file = os.path.join(tmat_dir, tmat_file)

        tmat_1000 = np.zeros((4,4), dtype=complex)
        tmat_0020 = np.zeros((4,4), dtype=complex)

        # read T-matrices
        ele_in, data = read_tmatrix_file(tmat_file) # in a.u.

        energies[ie] = ele_in * phys_h0

        # 2*pi**3/ele_in
        prefactor = 2 * np.pi**3 / ele_in
        # conversion to angstroem^2
        prefactor = prefactor * phys_a0**2

        # cycle over final vib states
        for key in data.keys():
            if key not in cs['total'].keys():
                print('calc_integral_cross_sections: ERROR - all keys should',
                        ' already be in cs dict!!!')

            tmat = data[key][1]

            if key == get_vib_state_string(1,0,0,0):
                tmat_1000 = tmat

            if key == get_vib_state_string(0,0,2,0):
                tmat_0020 = tmat

             # calculate \sum_{i,j=1}^4 |T_ij|^2 = trace(T^*T * T), where
            #  T^*T is hermitian conjugate of T
            hlp = np.trace(np.dot(np.conjugate(np.transpose(tmat)), tmat))
            # cross section for energy ele_in
            cs['total'][key][ie] = prefactor * hlp.real

            for isym in range(4):
                esym = sym_components[isym+1]
                pp = tmat[:,isym]
                hlp = np.dot(np.conjugate(pp), pp)
                cs[esym][key][ie] = prefactor * hlp.real

        # Fermi dyad
        a = 0.763
        b = 0.647
        tmat_1 = a * tmat_1000 - b * tmat_0020
        tmat_2 = b * tmat_1000 + a * tmat_0020

        hlp = np.trace(np.dot(np.conjugate(np.transpose(tmat_1)), tmat_1))
        cs['total']['fermi_1'][ie] = prefactor * hlp.real

        hlp = np.trace(np.dot(np.conjugate(np.transpose(tmat_2)), tmat_2))
        cs['total']['fermi_2'][ie] = prefactor * hlp.real

        for isym in range(4):
            esym = sym_components[isym+1]
            pp1 = tmat_1[:,isym]
            hlp1 = np.dot(np.conjugate(pp1), pp1)
            cs[esym]['fermi_1'][ie] = prefactor * hlp1.real
            pp2 = tmat_2[:,isym]
            hlp2 = np.dot(np.conjugate(pp2), pp2)
            cs[esym]['fermi_2'][ie] = prefactor * hlp2.real

    if save_cs:

        data = energies, elosses, cs
        save_cross_sections(data, output_dir, tmat_dir=tmat_dir)

    print('#' * 79)

    # in eV, eV, angstrom^2
    return energies, elosses, cs # vector, dict, dict of dicts


def save_cross_sections(data, output_dir, tmat_dir=None):

    energies, elosses, cs = data

    cs_dir = fdtools.create_dir_if_not_exist(output_dir)
    #dirname = 'cs_' + str(round(emin, 4)) + 'eV-'
    #dirname += str(ne) + '-' + str(round(emax, 4)) + 'eV'
    #cs_dir = os.path.join(output_dir, dirname)
    #cs_dir = fdtools.create_new_dir(cs_dir)
    print('Saving integral cross sections to directory "{}"'.format(cs_dir))

    for key in cs['total']:
        if key == 'fermi_1' or key == 'fermi_2':
            filename = 'integral_cs.vf_' + key + '.dt'
        else:
            #vib = get_vib_state_number(key)
            #filename = 'integral_cs.vf_' + str(vib[0]) + '.' + str(vib[1])
            #filename += '.' + str(vib[2]) + '.' + str(vib[3]) + '.dt'
            vib_str = get_vib_state_save_string(key)
            filename = 'integral_cs.vf_' + vib_str + '.dt'

        filename = os.path.join(cs_dir, filename)
        header = 'Integral cross section of vibrational excitations of CO2\n'
        header += 'VE (0,0,0,0) --> (ns,nt,nb,lb) = ' + key + '\n'
        header += 'electron energy loss (in eV) = '
        header += str(round(elosses[key], 8)) + '\n'
        if tmat_dir is not None:
            header += 'T-matrix data: ' + os.path.abspath(tmat_dir) + '\n'
        header += 'cross section is decomposed to contributions by the '
        header += 'symmetry of the incoming electron (p+, s, p-, pz)\n'
        header += 'electron energy (eV), total cross section (ang^2), '
        header += 'p+ cs (ang^2), s cs (ang^2), p- cs (ang^2), pz cs (ang^2)'

        print('Saving cs to vf = ' + key + ' to "{}"'.format(filename))

        data = np.column_stack((energies, cs['total'][key], cs['p+'][key],
            cs['s'][key], cs['p-'][key], cs['pz'][key]))
        np.savetxt(filename, data, header=header) 


def load_integral_cs_from_file(vib_state, cs_dir):
    '''
    Load electron energies and integral cross sections of given 
    vibrational state from file. Also return decomposition of cs
    to electron partial waves.
    '''

    fname = 'integral_cs.vf_' + get_vib_state_save_string(vib_state) + '.dt'
    fname = os.path.join(cs_dir, fname)

    # parse eloss energy
    with open(fname) as f:
        f.readline()
        f.readline()
        line = f.readline()
        line = line.strip()
        eloss = float(line.split()[-1])

    ele, cs, cs_pp, cs_s, cs_pm, cs_pz = np.loadtxt(fname, unpack=True)

    return eloss, ele, cs, cs_pp, cs_s, cs_pm, cs_pz


def load_all_tmatrices(tmat_dirs):
    '''
    Load all T-matrices from files and return them in arrays indexed by 
    incident electron energies for all final vibrational states that are 
    available.

    Input - list of T-matrix directories.
    '''

    print('-' * 79)
    print('Loading all T-matrices')
    print('-' * 79)

    # search for tmat files 
    print('T-matrix directories:')
    for d in tmat_dirs:
        print('  ', d)

    penergies = []
    tfiles = []
    # search tmat directories for tmat files
    # parse electron energies and save paths to tfiles list
    for folder in reversed(tmat_dirs):
        for dirpath, dirnames, fnames in os.walk(folder):
            for f in fnames:
                if fnmatch.fnmatch(f, 'tmat.ei*eV.dt'):
                    # extract initial electron energy from filename
                    s = f.replace('eV.dt', '')
                    e = s.replace('tmat.ei', '')
                    if e in penergies:
                        continue
                    else:
                        penergies.append(e)
                        tfiles.append(os.path.join(dirpath, f))

    penergies = [float(e) for e in penergies]

    # sort electron energies in ascending order and 
    #  tfiles in correspondence to that
    penergies = np.array(penergies)
    tfiles = np.array(tfiles)
    inds = penergies.argsort()
    penergies = penergies[inds]
    tfiles = tfiles[inds]

    ne = len(penergies)
    emin = penergies[0]
    emax = penergies[-1]

    energies = np.zeros(ne, dtype=float)
    print('  number of T-matrix files = ', ne)
    print('  emin = ', emin, ' eV')
    print('  emax = ', emax, ' eV')

    # tmats
    tmats = {}

    # dict of electron energy losses
    elosses = {}

    e, data = read_tmatrix_file(tfiles[-1])
    print('  number of final vib states = ', len(data))
    for key in data.keys():
        tmats[key] = np.zeros((ne, 4, 4), dtype=complex)
        elosses[key] = data[key][0] * phys_h0 # in eV

    # cycle over initial energies
    for ie in range(ne):

        pe = penergies[ie]
        tmat_file = tfiles[ie]

        # read T-matrices
        ele_in, data = read_tmatrix_file(tmat_file) # in a.u.

        energies[ie] = ele_in * phys_h0
        print('loading T-matrices for e = ', '%0.4f' % energies[ie] , ' eV')

        # cycle over final vib states
        for key in data.keys():

            tmat = data[key][1]
            tmats[key][ie] = tmat

    print('#' * 79)

    # in eV, eV, 
    return energies, elosses, tmats # vector, dict, dict of dicts


def calc_all_integral_cs(settings):
    '''
    Calculate integral cross sections for electron energies
    from emin to emax (number of energies = ne) and for all
    final vibrational state accessible at emax from T-matrices.

    Integral VE cross section for vib_i --> vib_f
    sigma(e) = 2*pi**3 / e * \sum_{i,j=1}^4 |T_ij|^2.

    The cross section can be decomposed to contributions of individual
    dynamics symmetries determined by the incoming electron. 
    sigma_j(e) = 2*pi**3 / e * \sum_{i=1}^4 |T_ij|^2 where column
    index j determines the symmetry of the incoming electron. 
    The full cross section is then
    sigma(e) = \sum_{j=1}^4 sigma_j(e).


    '''

    tmat_dirs = settings['tmat_dirs']
    output_dir = settings['output_dir']
    save_cs = settings['save_cs']

    print('-' * 79)
    print('Integral cross sections')
    print('-' * 79)

    # load T-matrices
    energies, elosses, tmats = load_all_tmatrices(tmat_dirs)
    # cross sections
    cs = {}
    sym_components = ['total', 'p+', 's', 'p-', 'pz']
    for c in sym_components:
        cs[c] = {}

    ne = len(energies)
    for esym in cs:
        for vib in tmats:
            cs[esym][vib] = np.zeros(ne, dtype=float)

    i = 1
    nv = len(tmats.keys())
    for key in tmats:

        pp = '[' + str(i) + '/' + str(nv) + ']'
        print(pp, 'calculating cs for vib = ', key)
        
        # tmat vector
        tmat = tmats[key]

        ele_in = energies / phys_h0
        # 2*pi**3/ele_in
        prefactor = 2 * np.pi**3 / ele_in
        # conversion to angstroem^2
        prefactor = prefactor * phys_a0**2

        # calculate \sum_{i,j=1}^4 |T_ij|^2 = trace(T^*T * T), where
        #  T^*T is hermitian conjugate of T
        tmath = np.conjugate(np.transpose(tmat, axes=(0,2,1)))
        hlp = [np.trace(np.dot(tmath[i], tmat[i])) for i in range(ne)]
        hlp = np.array(hlp)
        cs['total'][key] = prefactor * hlp.real

        for isym in range(4):
            esym = sym_components[isym+1]

            hlp = [np.dot(np.conjugate(tmat[i,:,isym]), tmat[i,:,isym]) 
                    for i in range(ne)]
            #pp = tmat[:,isym]
            #hlp = np.dot(np.conjugate(pp), pp)
            hlp = np.array(hlp)
            cs[esym][key] = prefactor * hlp.real

        i += 1

    if save_cs:

        data = energies, elosses, cs
        save_cross_sections(data, output_dir)

    print('#' * 79)

    # in eV, eV, angstrom^2
    return energies, elosses, cs # vector, dict, dict of dicts



def test():

    dirs = [
            'run_model1.full.0.01eV-500-1.0eV.30-20-60.1.00e-03',
            'run_model1.full.1.0eV-200-1.6eV.30-20-80.1.00e-04',
            'run_model1.full.1.6eV-200-2.0eV.30-20-80.1.00e-03',
            'run_model1.full.2.0eV-150-2.5eV.30-20-100.dbi_prec.1.00e-03',
            'run_model1.full.2.5eV-150-3.0eV.30-20-100.dbi_prec.1.00e-03',
            'run_model1.full.3.0eV-100-3.5eV.35-25-120.dbi_prec.1.00e-03',
            'run_model1.full.3.5eV-100-4.0eV.35-25-120.dbi_prec.1.00e-03',
            'run_model1.full.4.0eV-30-4.2929eV.40-30-140.dbi_prec.1.00e-03',
            'run_model1.full.4.2929eV-70-5.0eV.40-30-140.dbi_prec.1.00e-03',
            ]

    main_dir = '/home/jdvor/projects/CO2/results/model1/full/tmatrices'
    tmat_dirs = [os.path.join(main_dir, d) for d in dirs]

    output_dir = '/home/jdvor/projects/CO2/results/model1/full/cs2'
    fdtools.create_dir_if_not_exist(output_dir)
    settings = {}
    settings['tmat_dirs'] = tmat_dirs
    settings['output_dir'] = output_dir
    settings['save_cs'] = True

    calc_all_integral_cs(settings)


def collect_cs(settings):
    '''
    Collect cross sections calculated from T-matrices of different runs.
    '''

    main_dir = settings['main_dir']
    model_dirs = settings['model_dirs']
    cs_dir_name = settings['cs_dir_name']
    save_cs = settings['save_cs']

    cs_dir = os.path.join(main_dir, cs_dir_name)
    fdtools.create_dir_if_not_exist(cs_dir)
    output_dir = cs_dir

    cs_settings = {}
    cs_settings['save_cs'] = False # dont save partial data
    cs_settings['output_dir'] = cs_dir
    sym_components = ['total', 'p+', 's', 'p-', 'pz']

    # gradually calculate cs and concatenate them
    for i in range(len(model_dirs)):

        model_dir = model_dirs[i]
        tmat_dir = os.path.join(main_dir, 'tmatrices', model_dir, 'tmatrix')
        cs_settings['tmat_dir'] = tmat_dir
    
        ele, eloss, cs = calc_integral_cross_sections(cs_settings)

        if i == 0:
            col_ele = ele
            col_eloss = eloss
            col_cs = cs
        else:
            col_eloss = eloss

            pcs = np.zeros_like(col_ele)
            col_ele = np.concatenate((col_ele, ele[1:]))
        
            for key in cs['total']:
                if key in col_cs['total']:
                    for esym in sym_components:
                        col_cs[esym][key] = np.concatenate((col_cs[esym][key],
                            cs[esym][key][1:]))

                # if final state is not accessible for lower energies,
                # add vector of zeros pcs
                else:
                    for esym in sym_components:
                        col_cs[esym][key] = np.concatenate((pcs, 
                            cs[esym][key][1:]))


    data = col_ele, col_eloss, col_cs
    tmat_dir = os.path.join(main_dir, 'tmatrices')
    if save_cs:
        save_cross_sections(data, output_dir, tmat_dir=tmat_dir)

    return col_ele, col_eloss, col_cs


def decompose_cs_in_vf_syms(eloss, cs):
    '''
    Decompose cross sections according to symmetries of final
    vibrational states Sigma_g, Sigma_u, Pi_g, Pi_u, Delta_g, 
    Delta_u (should be zero).
    '''

    decomp_eloss = {}
    decomp_cs = {}
    decomp_eloss['all'] = eloss
    decomp_cs['all'] = cs
    syms = ['Sigma_g', 'Sigma_u', 'Pi_g', 'Pi_u', 'Delta_g', 'Delta_u', 'other']
    for s in syms:
        decomp_eloss[s] = {}
        decomp_cs[s] = {}

    print(decomp_eloss)

    for state in cs.keys():
        if state[0] != '(' and state[-1] != ')':
            continue

        sym = determine_vib_state_sym(state)
        decomp_eloss[sym][state] = eloss[state]
        decomp_cs[sym][state] = cs[state]

    for key in decomp_cs.keys():
        print('SYMMETRY = ', key)
        print(decomp_cs[key].keys())
        print()

    return decomp_eloss, decomp_cs # dict, dict of dicts


def decompose_cs_in_nt_quanta(eloss, cs):
    '''
    Decompose cross sections according to number of quanta in
    asymmetric stretch.
    '''

    decomp_eloss = {}
    decomp_cs = {}
    decomp_eloss['all'] = eloss
    decomp_cs['all'] = cs

    # first find max nt
    nt_max = 0
    for state in cs.keys():
        if state[0] != '(' and state[-1] != ')':
            continue

        ns, nt, nb, lb = get_vib_state_number(state)
        if nt > nt_max:
            nt_max = nt

    # create subdicts
    for nt in range(nt_max + 1):
        key = 'nt_' + str(nt)
        decomp_eloss[key] = {}
        decomp_cs[key] = {}

    for state in cs.keys():
        if state[0] != '(' and state[-1] != ')':
            continue

        ns, nt, nb, lb = get_vib_state_number(state)
        key = 'nt_' + str(nt)

        decomp_eloss[key][state] = eloss[state]
        decomp_cs[key][state] = cs[state]

    for nt in range(nt_max+1):
        print('nt = ', nt)
        key = 'nt_' + str(nt)
        print(decomp_cs[key].keys())
        print()

    return decomp_eloss, decomp_cs # dict, dict of dicts


def get_polyad_vib_states(sym, max_order):
    '''
    Generate polyad vibrational state strings.

    Sigma_g polyads: (n, 0, 2*m, 0), n + m = fixed = order
        e.g. for order = 2 we get triad: (2, 0, 0, 0), (1, 0, 2, 0), 
            (0, 0, 4, 0).

    Pi_u polyads: (n, 0, 2*m+1, 0), n + m = fixed = order
        e.g. for order = 2 we get triad: (2, 0, 1, 0), (1, 0, 3, 0), 
            (0, 0, 5, 0).

    Delta_g polyads: (n, 0, 2*m, 2), n + m = fixed = order
        e.g. for order = 2 we get triad: (2, 0, 0, 2), (1, 0, 2, 2), 
            (0, 0, 4, 2).
    '''

    polyads = {}
    polyads['all'] = []

    if sym == 'Sigma_g':
        vib_state = get_vib_state_string(ns, 0, 2*mb, 0)

        for nsum in range(1, max_order+1):
            ns = nsum
            mb = 0
            key = 'polyad_' + str(nsum)
            polyads[key] = []

            for i in range(nsum + 1):
                ns = nsum - i
                mb = i
                vib_state = get_vib_state_string(ns, 0, 2*mb, 0)
                polyads[key].append(vib_state)
                polyads['all'].append(vib_state)

    elif sym == 'Pi_u':

        for nsum in range(1, max_order+1):
            ns = nsum
            mb = 0
            key = 'polyad_' + str(nsum)
            polyads[key] = []

            for i in range(nsum + 1):
                ns = nsum - i
                mb = i
                vib_state = get_vib_state_string(ns, 0, 2*mb+1, 1)
                polyads[key].append(vib_state)
                polyads['all'].append(vib_state)

    elif sym == 'Delta_g':

        for nsum in range(1, max_order+1):
            ns = nsum
            mb = 0
            key = 'polyad_' + str(nsum)
            polyads[key] = []

            for i in range(nsum + 1):
                ns = nsum - i
                mb = i
                if mb == 0:
                    continue

                vib_state = get_vib_state_string(ns, 0, 2*mb, 2)
                polyads[key].append(vib_state)
                polyads['all'].append(vib_state)

    else:
        print('get_polyad_cs: Uknown symmetry! STOP!')
        raise SystemExit()

    return polyads


def get_polyad_cs(sym, eloss, cs):


    if sym == 'Sigma_g':

        polyad_eloss = {}
        polyad_cs = {}
        polyad_eloss['all'] = {}
        polyad_cs['all'] = {}

        for nsum in range(1, 100):
            ns = nsum
            mb = 0
            vib_state = get_vib_state_string(ns, 0, 2*mb, 0)
            if vib_state in cs:
                key = 'polyad_' + str(nsum)
                polyad_eloss[key] = {}
                polyad_cs[key] = {}
                print('Getting ' + key)
            else:
                break

            for i in range(nsum + 1):
                ns = nsum - i
                mb = i
                vib = get_vib_state_string(ns, 0, 2*mb, 0)
                polyad_eloss[key][vib] = eloss[vib]
                polyad_cs[key][vib] = cs[vib]
                polyad_eloss['all'][vib] = eloss[vib]
                polyad_cs['all'][vib] = cs[vib]


    else:
        print('get_polyad_cs: Uknown symmetry! STOP!')
        raise SystemExit()


    return polyad_eloss, polyad_cs


def plot_polyad_cs(vib_states, settings):

    use_tex = settings['use_tex']
    sym = settings['sym']
    polyad_order = settings['polyad_order']
    cs_dir = settings['cs_dir']

    save = settings['save']
    filename = settings['filename']
    show = settings['show']

    if use_tex:
        plt.rcParams['text.latex.preamble'] = [r'\usepackage{lmodern}', r'\usepackage{bm}']
        params = {'text.usetex' : True,
                'font.size' : 10,
                'font.family': 'serif',
                #'text.latex.unicode': True
                }
        plt.rcParams.update(params)
      
    if use_tex:
        if sym == 'all':
            sym_label = 'all'
        elif sym == 'Sigma_g':
            sym_label = r'$\Sigma_\mathrm{g}^+$'
        elif sym == 'Sigma_u':
            sym_label = r'$\Sigma_\mathrm{u}^+$'
        elif sym == 'Pi_g':
            sym_label = r'$\Pi_\mathrm{g}$'
        elif sym == 'Pi_u':
            sym_label = r'$\Pi_\mathrm{u}$'
        elif sym == 'Delta_g':
            sym_label = r'$\Delta_\mathrm{g}$'
        elif sym == 'Delta_u':
            sym_label = r'$\Delta_\mathrm{u}$'
        else:
            sym_label = sym
    else:
        sym_label = sym


    fig = plt.figure()
    ax = fig.add_subplot(111)
    ax.xaxis.set_minor_locator(AutoMinorLocator(4))
    ax.yaxis.set_minor_locator(AutoMinorLocator(4))
    ax.xaxis.set_ticks_position('both')
    ax.yaxis.set_ticks_position('both')

    ax.set_xlabel('Incident Electron Energy (eV)')
    ax.set_ylabel(r'Cross section ($10^{-16}$ cm$^2$)')

    if sym == 'Sigma_g':
        t = '($n$, 0, $2m$, 0)'
    if sym == 'Pi_u':
        t = '($n$, 0, $2m+1$, 1)'
    if sym == 'Delta_g':
        t = '($n$, 0, $2m$, 2)'

    title = r'VE cross sections of CO$_2$ - ' + sym_label
    title += ' polyad ' + t + ' with $n + m =$ ' + str(polyad_order)
    ax.set_title(title)

    eloss, ele, cs, cs_pp, cs_s, cs_pm, cs_pz = load_integral_cs_from_file(
            vib_states[0], cs_dir)

    eloss_label = '%.2f' % eloss

    ax.text(0.05, 0.93, 'Eloss = ' + eloss_label + ' eV', transform=ax.transAxes)
    ind = 0
    for i in range(len(ele)):
        if cs[i] == 0.0:
            ind = i

    for vib in vib_states:
        eloss, ele, cs, cs_pp, cs_s, cs_pm, cs_pz = load_integral_cs_from_file(
            vib, cs_dir)
        ax.plot(ele[ind:], cs[ind:], label=vib)

    ax.legend(frameon=False)

    if save:
        print('Saving cs plot to "{}"'.format(filename))
        fig.savefig(filename, bbox_inches='tight')
   
    if show:
        plt.show()
    plt.close()



def plot_cs(vib_states, cs_files, settings):

    use_tex = settings['use_tex']

    save = settings['save']
    filename = settings['filename']
    show = settings['show']

    if use_tex:
        plt.rcParams['text.latex.preamble'] = [r'\usepackage{lmodern}', r'\usepackage{bm}']
        params = {'text.usetex' : True,
                'font.size' : 10,
                'font.family': 'serif',
                #'text.latex.unicode': True
                }
        plt.rcParams.update(params)
      

    fig = plt.figure()
    ax = fig.add_subplot(111)
    #ax.set_xlim([-0.1 + ex[0], ex[-1]])
    #ax.set_ylim([-0.1 + ey[0], ey[-1]])
    ax.xaxis.set_minor_locator(AutoMinorLocator(4))
    ax.yaxis.set_minor_locator(AutoMinorLocator(4))
    ax.xaxis.set_ticks_position('both')
    ax.yaxis.set_ticks_position('both')

    ax.set_xlabel('Incident Electron Energy (eV)')
    ax.set_ylabel(r'Cross section ($10^{-16}$ cm$^2$)')

    #title = r'VE cross sections of CO$_2$ - model 1 (solid lines), model 2 (dashed lines)'
    title = r'VE cross sections of CO$_2$ - effect of the $\Sigma$ discrete state'
    ax.set_title(title)

    for i in range(len(cs_files)):

        energies, cs = np.loadtxt(cs_files[i], unpack=True, usecols=(0,1))

        label = r'$\nu_\mathrm{f} = $' + vib_states[i][1]
        if vib_states[i][0] == 'with Sigma':
            label += r', with $\Sigma$ state'
        elif vib_states[i][0] == 'without Sigma':
            label += r', without $\Sigma$ state'
       
        #if vib_states[i][0] == 'model1':
        #    dashes = [1,0]
        #elif vib_states[i][0] == 'model2':
        #    dashes = [4,2]
        dashes = [1,0]
        #if vib_states[i][0] == 'without Sigma':
        #    dashes = [4,2]

        ax.plot(energies, cs, label=label, dashes=dashes)

    ax.legend(frameon=False)

    if save:
        print('Saving cs plot to "{}"'.format(filename))
        fig.savefig(filename, bbox_inches='tight')
   
    if show:
        plt.show()
    plt.close()


def plot_compare_cs_frozen_models():

    output_dir = 'cs_frozen_models'
   # use_tex = settings['use_tex']

   # save = settings['save']
   # filename = settings['filename']
   # show = settings['show']

    use_tex = True
    save = True
    show = False

    if use_tex:
        plt.rcParams['text.latex.preamble'] = [r'\usepackage{lmodern}', r'\usepackage{bm}']
        params = {'text.usetex' : True,
                'font.size' : 10,
                'font.family': 'serif',
                #'text.latex.unicode': True
                }
        plt.rcParams.update(params)
      

    fig = plt.figure()
    ax = fig.add_subplot(111)
    #ax.set_xlim([-0.1 + ex[0], ex[-1]])
    #ax.set_ylim([-0.1 + ey[0], ey[-1]])
    ax.xaxis.set_minor_locator(AutoMinorLocator(4))
    ax.yaxis.set_minor_locator(AutoMinorLocator(4))
    ax.xaxis.set_ticks_position('both')
    ax.yaxis.set_ticks_position('both')

    ax.set_xlabel('Incident Electron Energy (eV)')
    ax.set_ylabel(r'Cross section ($10^{-16}$ cm$^2$)')

    title = r'VE cross sections of CO$_2$ - model 1'
    ax.set_title(title)

    vib = get_vib_state_string(0,0,9,1)

    filename = 'cs_comparison_frozen_models_vib_'
    filename += get_vib_state_save_string(vib) + '_partial_waves.pdf'
    filename = os.path.join(output_dir, filename)

    cs_dir = '/home/jdvor/projects/CO2/results/model1/full/cs'
    eloss, ele, cs, cs_pp, cs_s, cs_pm, cs_pz = load_integral_cs_from_file(vib, cs_dir)
    label0 = 'full ' + vib
    label = label0
    col = 'C0'
    ax.plot(ele, cs, col, label=label)
    label = label0 + ', $p_+$'
    dashes = [4,2]
    ax.plot(ele, cs_pp, col, label=label, dashes=dashes)
    label = label0 + ', $s$'
    dashes = [1,1]
    ax.plot(ele, cs_s, col, label=label, dashes=dashes)
    #label = label0 + ', $p_\mathrm{z}$'
    #ax.plot(ele, cs_pz, col, label=label)


  #  cs_dir = '/home/jdvor/projects/CO2/results/model1/frozen_bending_and_asym/cs'
  #  eloss, ele, cs, cs_pp, cs_s, cs_pm, cs_pz = load_integral_cs_from_file(vib, cs_dir)
  #  label0 = 'frozen bending, asym ' + vib
  #  label = label0
  #  col = 'C1'
  #  ax.plot(ele, cs, col, label=label)
  #  label = label0 + ', $p_+$'
  #  dashes = [4,2]
  #  ax.plot(ele, cs_pp, col, label=label, dashes=dashes)
  #  label = label0 + ', $s$'
  #  dashes = [1,1]
  #  ax.plot(ele, cs_s, col, label=label, dashes=dashes)

    cs_dir = '/home/jdvor/projects/CO2/results/model1/frozen_sym_and_asym/cs'
    eloss, ele, cs, cs_pp, cs_s, cs_pm, cs_pz = load_integral_cs_from_file(vib, cs_dir)
    label0 = 'frozen sym, asym ' + vib
    label = label0
    col = 'C1'
    ax.plot(ele, cs, col, label=label)
    label = label0 + ', $p_+$'
    dashes = [4,2]
    ax.plot(ele, cs_pp, col, label=label, dashes=dashes)
    label = label0 + ', $s$'
    dashes = [1,1]
    ax.plot(ele, cs_s, col, label=label, dashes=dashes)


   # cs_dir = '/home/jdvor/projects/CO2/results/model1/frozen_asym/cs'
   # eloss, ele, cs, cs_pp, cs_s, cs_pm, cs_pz = load_integral_cs_from_file(vib, cs_dir)
   # label = 'frozen asym ' + vib
   # ax.plot(ele, cs, label=label)

   # cs_dir = '/home/jdvor/projects/CO2/results/model1/frozen_bending_and_asym/cs'
   # eloss, ele, cs, cs_pp, cs_s, cs_pm, cs_pz = load_integral_cs_from_file(vib, cs_dir)
   # label = 'frozen bending, asym ' + vib
   # ax.plot(ele, cs, label=label)

   # cs_dir = '/home/jdvor/projects/CO2/results/model1/frozen_sym_and_asym/cs'
   # eloss, ele, cs, cs_pp, cs_s, cs_pm, cs_pz = load_integral_cs_from_file(vib, cs_dir)
   # label = 'frozen sym, asym ' + vib
   # ax.plot(ele, cs, label=label)


    ax.legend(frameon=False)

    if save:
        print('Saving cs plot to "{}"'.format(filename))
        fig.savefig(filename, bbox_inches='tight')
   
    if show:
        plt.show()
    plt.close()


def plot_compare_cs_frozen_models2():

    output_dir = 'cs_pure_sym_stretch'
   # use_tex = settings['use_tex']

   # save = settings['save']
   # filename = settings['filename']
   # show = settings['show']

    use_tex = True
    save = True
    show = False

    if use_tex:
        plt.rcParams['text.latex.preamble'] = [r'\usepackage{lmodern}', r'\usepackage{bm}']
        params = {'text.usetex' : True,
                'font.size' : 10,
                'font.family': 'serif',
                #'text.latex.unicode': True
                }
        plt.rcParams.update(params)
      

    fig = plt.figure(figsize=(8,11))
    ax = fig.add_subplot(111)
    #ax.set_xlim([-0.1 + ex[0], ex[-1]])
    #ax.set_ylim([-0.1 + ey[0], ey[-1]])
    ax.xaxis.set_minor_locator(AutoMinorLocator(4))
    ax.yaxis.set_minor_locator(AutoMinorLocator(4))
    ax.xaxis.set_ticks_position('both')
    ax.yaxis.set_ticks_position('both')
    ax.yaxis.set_ticklabels([])

    ax.set_xlabel('Incident Electron Energy (eV)')
    ax.set_ylabel(r'Cross section (arb. units)')

    ax.set_xlim([2.8, 5.0])
    ax.set_ylim([-1.5, 25.0])

    #title = r'VE cross sections of CO$_2$ - model 1 - 1D sym stretch model'
    title = r'VE cross sections of CO$_2$ - model 1 - full model'
    ax.set_title(title)

    vib = get_vib_state_string(1,0,0,0)

    #filename = 'cs_1D_sym_model_2.pdf'
    filename = 'cs_full_model_2.pdf'
    #filename += get_vib_state_save_string(vib) + '.pdf'
    filename = os.path.join(output_dir, filename)

   # cs_dir = '/home/jdvor/projects/CO2/results/model1/full/cs'
   # eloss, ele, cs, cs_pp, cs_s, cs_pm, cs_pz = load_integral_cs_from_file(vib, cs_dir)
   # label = 'full ' + vib
   # col = 'C0'
   # ax.plot(ele, cs, col, label=label)

    cs_dir = '/home/jdvor/projects/CO2/results/model1/full/cs'
   # cs_dir = '/home/jdvor/projects/CO2/results/model1/frozen_bending_and_asym/cs'

    vion_vib_energies = np.loadtxt('./vion_vib_energies_sym_stretch.dt')
    for i in range(9):
        e = vion_vib_energies[i] * phys_h0
        ax.vlines(e, -1.0, 25.0, alpha=0.5, linewidth=0.5)
        label = r'$\nu_\mathrm{s}=$ ' + str(i)
        ax.text(e + 0.015, -1.2, label, rotation=90)

    dy = 1.1
    x1 = 4.79
    x2 = 2.93
    for i in range(23):
        vib = get_vib_state_string(i,0,0,0)
        col = 'C' + str(i)
        eloss, ele, cs, cs_pp, cs_s, cs_pm, cs_pz = load_integral_cs_from_file(vib, cs_dir)
        label = vib
        cs = cs / np.amax(cs) + i * dy
        ax.plot(ele, cs, color=col, label=label)
        
        x = x1
        if i > 10:
            x = x2

        ax.text(x, i * dy + 0.2, vib, color=col)

    #ax.legend(frameon=False)

    if save:
        print('Saving cs plot to "{}"'.format(filename))
        fig.savefig(filename, bbox_inches='tight')
   
    if show:
        plt.show()
    plt.close()


def plot_compare_cs_frozen_models3():

    output_dir = 'cs_pure_sym_stretch'
   # use_tex = settings['use_tex']

   # save = settings['save']
   # filename = settings['filename']
   # show = settings['show']

    use_tex = True
    save = True
    show = False

    if use_tex:
        plt.rcParams['text.latex.preamble'] = [r'\usepackage{lmodern}', r'\usepackage{bm}']
        params = {'text.usetex' : True,
                'font.size' : 10,
                'font.family': 'serif',
                #'text.latex.unicode': True
                }
        plt.rcParams.update(params)
      

    fig = plt.figure()
    ax = fig.add_subplot(111)
    #ax.set_xlim([-0.1 + ex[0], ex[-1]])
    #ax.set_ylim([-0.1 + ey[0], ey[-1]])
    ax.xaxis.set_minor_locator(AutoMinorLocator(4))
    ax.yaxis.set_minor_locator(AutoMinorLocator(4))
    ax.xaxis.set_ticks_position('both')
    ax.yaxis.set_ticks_position('both')
    ax.xaxis.set_ticklabels([])

    ax.set_ylabel('Incident Electron Energy (eV)')
    ax.set_xlabel(r'Cross section (arb. units)')

    #ax.set_ylim([2.8, 5.0])

    #title = r'VE cross sections of CO$_2$ - model 1 - 1D sym stretch model'
    title = r'VE cross sections of CO$_2$ - model 1 - full model'
    ax.set_title(title)

    vib = get_vib_state_string(1,0,0,0)

    #filename = 'cs_1D_sym_model_v2.pdf'
    filename = 'cs_full_model_v1.pdf'
    #filename += get_vib_state_save_string(vib) + '.pdf'
    filename = os.path.join(output_dir, filename)
    #filename = fdtools.create_new_filename(filename)

   # cs_dir = '/home/jdvor/projects/CO2/results/model1/full/cs'
   # eloss, ele, cs, cs_pp, cs_s, cs_pm, cs_pz = load_integral_cs_from_file(vib, cs_dir)
   # label = 'full ' + vib
   # col = 'C0'
   # ax.plot(ele, cs, col, label=label)

    cs_dir = '/home/jdvor/projects/CO2/results/model1/full/cs'
   # cs_dir = '/home/jdvor/projects/CO2/results/model1/frozen_bending_and_asym/cs'

    dx = 1.1
    y1 = 0.1 + 2.8
    y2 = 4.7
    y1 = 0.1
    for i in range(23):
        vib = get_vib_state_string(i,0,0,0)
        col = 'C' + str(i)
        eloss, ele, cs, cs_pp, cs_s, cs_pm, cs_pz = load_integral_cs_from_file(vib, cs_dir)
        label = vib
        cs = -cs / np.amax(cs) + i * dx
        ax.plot(cs, ele, color=col, label=label)
       
        label = r'\scriptsize{' + vib + '}'
        y = y1
        #if i < 11:
        #    y = y2
        ax.text((i -1) * dx + 0.2, y, label, color=col, rotation=90)

    #ax.legend(frameon=False)

    if save:
        print('Saving cs plot to "{}"'.format(filename))
        fig.savefig(filename, bbox_inches='tight')
   
    if show:
        plt.show()
    plt.close()




if __name__ == '__main__':
    #plot_compare_cs_frozen_models2()

    test()
