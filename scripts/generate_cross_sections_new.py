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


def determine_vib_state_sym2(vib_string):
    '''
    Return symmetry of the vibrational state (ns,nt,nb,lb)
    and also separate states according to nt.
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
            sym = 'Sigma_g_nt' + str(nt)
        elif np.abs(lb) == 1:
            sym = 'Pi_u_nt' + str(nt)
        elif np.abs(lb) == 2:
            sym = 'Delta_g_nt' + str(nt)
        else:
            sym = 'other'
    # nt odd
    else:
        if lb == 0:
            sym = 'Sigma_u_nt' + str(nt)
        elif np.abs(lb) == 1:
            sym = 'Pi_g_nt' + str(nt)
        elif np.abs(lb) == 2:
            sym = 'Delta_u_nt' + str(nt)
        else:
            sym = 'other'

    return sym # return string vib symmetry


def sort_vib_states_to_polyads(vib_states):
    '''
    Generate polyad vibrational state strings.

    Sigma_g polyads: (n, 0, 2*m, 0), n + m = fixed = order
        e.g. for order = 2 we get triad: (2, 0, 0, 0), (1, 0, 2, 0), 
            (0, 0, 4, 0).

    Sigma_u polyads: (n, 1, 2*m, 0), n + m = fixed = order
        e.g. for order = 2 we get triad: (2, 1, 0, 0), (1, 1, 2, 0), 
            (0, 1, 4, 0).

    Pi_g polyads: (n, 1, 2*m+1, 0), n + m = fixed = order
        e.g. for order = 2 we get triad: (2, 1, 1, 0), (1, 1, 3, 0), 
            (0, 1, 5, 0).

    Pi_u polyads: (n, 0, 2*m+1, 0), n + m = fixed = order
        e.g. for order = 2 we get triad: (2, 0, 1, 0), (1, 0, 3, 0), 
            (0, 0, 5, 0).

    Delta_g polyads: (n, 0, 2*m, 2), n + m = fixed = order
        e.g. for order = 2 we get triad: (2, 0, 0, 2), (1, 0, 2, 2), 
            (0, 0, 4, 2).
    '''

    polyads = {}
    polyads['all'] = vib_states

    syms = ['Sigma_g_nt0', 'Sigma_g_nt2', 'Pi_u_nt0', 'Pi_u_nt2',
            'Delta_g_nt0', 'Delta_g_nt2', 'Sigma_u_nt1', 'Pi_g_nt1']

    for s in syms:
        polyads[s] = []

    polyads['other'] = []

    for vib in vib_states:
        sym = determine_vib_state_sym2(vib)
        if sym in syms:
            polyads[sym].append(vib)
        else:
            polyads['other'].append(vib)

    return polyads # dict of lists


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


def calc_integral_harmonic_cs(data, settings):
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
    energies, elosses, tmats = data

    output_dir = settings['output_dir']
    save_cs = settings['save_cs']

    print('-' * 79)
    print('Integral cross sections')
    print('-' * 79)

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
        save_harmonic_cs(data, output_dir)

    print('#' * 79)

    # in eV, eV, angstrom^2
    return energies, elosses, cs # vector, dict, dict of dicts


def save_harmonic_cs(data, output_dir, tmat_dir=None):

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


def calc_integral_anharmonic_cs(data, settings):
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
    energies, elosses, tmats = data

    coef_dir = settings['coef_dir']
    output_dir = settings['output_dir']
    save_cs = settings['save_cs']

    eps = 1.0e-12
    ns_max = 40
    nb_max = 80

    print('-' * 79)
    print('Integral cross sections')
    print('-' * 79)

    vsyms = ['Sigma_g_nt0', 'Sigma_g_nt2', 'Pi_u_nt0', 'Pi_u_nt2',
            'Delta_g_nt0', 'Delta_g_nt2', 'Sigma_u_nt1', 'Pi_g_nt1']

    esyms = ['total', 'p+', 's', 'p-', 'pz']

    coef_files = ['co2levels_l2=0_n3=0.txt',
                  'co2levels_l2=0_n3=2.txt',
                  'co2levels_l2=1_n3=0.txt',
                  'co2levels_l2=1_n3=2.txt',
                  'co2levels_l2=2_n3=0.txt',
                  'co2levels_l2=2_n3=2.txt',
                  'co2levels_l2=0_n3=1.txt',
                  'co2levels_l2=1_n3=1.txt',
                  ]

    nts = [0, 2, 0, 2, 0, 2, 1, 1]
    lbs = [0, 0, 1, 1, 2, 2, 0, 1]

    if save_cs:
        for vsym in vsyms:
            dirname = os.path.join(output_dir, 'polyad_' + vsym)
            fdtools.create_dir_if_not_exist(dirname)

        dirname = os.path.join(output_dir, 'other_harmonic')
        fdtools.create_dir_if_not_exist(dirname)

        filename = 'README.txt'
        filename = os.path.join(output_dir, filename)
        with open(filename, 'w') as f:
            f.write('This directory contains integral VE cross sections ')
            f.write('of CO2\n')
            f.write('The final vibrational states are members of Fermi polyads')
            f.write(' of symmetries Sigma_g^+, Sigma_u^+, Pi_g, Pi_u, Delta_g.\n')
            f.write('In addition, the states are separated based on number ')
            f.write('of quanta of asymmetric stretch nt.\n')
            f.write('We consider nt = 0, 1, 2 since states with nt > 2 ')
            f.write('contribute negligible to the 2D spectrum.\n')
            f.write('In total, we have 8 groups:\n')
            f.write('  Sigma_g^+ with nt = 0\n')
            f.write('  Sigma_g^+ with nt = 2\n')
            f.write('  Sigma_u^+ with nt = 1\n')
            f.write('  Pi_u with nt = 0\n')
            f.write('  Pi_u with nt = 2\n')
            f.write('  Pi_g with nt = 1\n')
            f.write('  Delta_g with nt = 0\n')
            f.write('  Delta_g with nt = 2\n')
            f.write('\n')
            f.write('NOTE that if lb /= 0, then only states with lb > 0 are ')
            f.write('stored. Total cross sections for states with lb < 0 are ')
            f.write('the same.\n')
            f.write('\n')
            f.write('NOTE that each polyad subdirectory contains overview ')
            f.write('about anharmonic states.\n')
            f.write('\n')
            f.write('The subdirectory other_harmonic contains cross sections ')
            f.write('to the rest of harmonic states (nt > 2).')
            

    cs = {}
    eloss = {}
    for vs in vsyms:
        cs[vs] = {}
        eloss[vs] = {}
        for es in esyms:
            cs[vs][es] = {}

    eloss['all_FR'] = {}
    cs['all_FR'] = {}
    for es in esyms:
        cs['all_FR'][es] = {}

    eloss['other'] = {}
    cs['other'] = {}
    for es in esyms:
        cs['other'][es] = {}

    # all harmonic states
    vib_states = tmats.keys()
    # get polyad states
    polyads = sort_vib_states_to_polyads(vib_states)

    ne = len(energies)
    #for esym in cs:
    #    for vib in tmats:
    #        cs[esym][vib] = np.zeros(ne, dtype=float)

    # load coefficients of anharmonic states in harmonic basis from file
    def load_coefs(vsym):
        i = vsyms.index(vsym)
        f = os.path.join(coef_dir, coef_files[i])
        data = np.loadtxt(f)
        en = data[:,2]
        coef_matrix = data[:,3:]
        return en, coef_matrix

    # from column index determine vib state
    def get_column_state(col_ind, vsym):
        i = vsyms.index(vsym)
        lb = lbs[i]
        nt = nts[i]
        j = 0 
        for ns in range(ns_max + 1):
            for nb in range(lb, nb_max + 1, 2):
                if col_ind == j:
                    return get_vib_state_string(ns, nt, nb, lb)
                j += 1

    # from the full vector of coefficients find dominant contributions (> eps)
    #  and return the dominant coefs and corresponding harmonic states
    def get_dominant_harmonic_states(coef_vector, vsym):
        mask = np.abs(coef_vector) > eps
        dominant_coefs = coef_vector[mask]
        col = np.argwhere(mask)
        dominant_states = [get_column_state(col[j], vsym) for j in range(len(col))]

        # our symmetric stretch is defined with -1 wrt the approach of Chedin79
        # thus, it is necessary to change sign of coefficients with odd quanta
        # of symmetric stretch ns
        i = 0
        for vib in dominant_states:
            ns, nt, nb, lb = get_vib_state_number(vib)
            if ns % 2 == 1:
                dominant_coefs[i] = -1.0 * dominant_coefs[i]
            i += 1

        return dominant_coefs, dominant_states

    # anharmonic T-matrix of state v is given by
    #  T_v = \sum_n c_n * t_n,
    #  where t_n is harmonic T-matrix
    def get_anharmonic_tmat(coef_vector, vsym):
        c_n, states = get_dominant_harmonic_states(coef_vector, vsym)
        tmat = np.zeros((ne,4,4), dtype=complex)
        for i in range(len(c_n)):
            vib = states[i]
            if vib not in tmats.keys():
                tmat = None
            else:
                if vib not in polyads[vsym]:
                    print('state ', vib, ' is not in polyad')

                tmat += c_n[i] * tmats[states[i]]
        return tmat, c_n, states

    
    # calculate cross sections to anharmonic states belonging to Fermi polyads
    for vsym in vsyms:

        if save_cs:
            dirname = os.path.join(output_dir, 'polyad_' + vsym)
            filename = 'overview_' + vsym + '.dt'
            filename = os.path.join(dirname, filename)
            f = open(filename, 'w')
            f.write('# Overview of states of Fermi polyad ' + vsym + '\n')
            f.write('# n, eloss (eV), mixed harmonic states (ns,nt,nb,lb)\n')

        en, coef_matrix = load_coefs(vsym)
        nrows = coef_matrix.shape[0]
        for nu in range(nrows):

            coefs = coef_matrix[nu,:]

            tmat, dom_coefs, dom_states = get_anharmonic_tmat(coefs, vsym)
            if tmat is None:
                break

            pcs = get_integral_cs_from_tmat(energies, tmat)

            key = 'fermi_' + vsym + '_' + str(nu+1)
            print(key)
      
            # for states with |lb| > 0, multiply total cs by factor 2 to 
            #  take into account states with |lb| and -|lb|
            # decomposition to electron partial waves is only for states
            #  lb > 0, i.e. doesn't include the factor 2
            # saved cs don't include the factor 2
            if vsym in ['Pi_u_nt0', 'Pi_u_nt2', 'Pi_g_nt1', 'Delta_g_nt0',
                    'Delta_g_nt2']:
                factor_lb = 2.0
            else:
                factor_lb = 1.0

            peloss = en[nu]
            eloss['all_FR'][key] = peloss
            eloss[vsym][key] = peloss
            i = 0
            for esym in esyms:
                if esym == 'total':
                    cs['all_FR'][esym][key] = factor_lb * pcs[i]
                    cs[vsym][esym][key] = factor_lb * pcs[i]
                else:
                    cs['all_FR'][esym][key] = pcs[i]
                    cs[vsym][esym][key] = pcs[i]
                i += 1


            if save_cs:
                line = str(nu+1) + '   ' + '%0.4f' % peloss 
                line += '    ' + str(dom_states) + '\n'
                f.write(line)
                dirname = os.path.join(output_dir, 'polyad_' + vsym)
                data = energies, peloss, pcs, dom_coefs, dom_states
                save_one_anharmonic_cs(key, data, dirname)


        if save_cs:
            f.close()
    
    # calculate cs for harmonic states that are not coupled through
    # the Fermi resonance
    for vib in polyads['other']:

        if determine_vib_state_sym(vib) == 'Delta_u':
            continue

        ns, nt, nb, lb = get_vib_state_number(vib)
        if lb < 0:
            continue

        if nt < 3:
            print('harmonic state ' + vib + ' is not coupled through', 
                ' Fermi dyad')

        tmat = tmats[vib]
        pcs = get_integral_cs_from_tmat(energies, tmat)
        eloss['other'][vib] = elosses[vib]
        i = 0
        for esym in esyms:
            cs['other'][esym][vib] = pcs[i]
            i += 1

        if save_cs:
            dirname = os.path.join(output_dir, 'other_harmonic')
            data = energies, peloss, pcs
            save_one_harmonic_cs(vib, data, dirname)

    print('#' * 79)

    # in eV, eV, angstrom^2
    return energies, eloss, cs # vector, dict of dicts, dict of dicts of dicts


def get_integral_cs_from_tmat(energies, tmat):
    '''
    Return integral cross section to one final vibrational state
    from given vector of T-matrices for incident electron energies (in eV).
    Return also decomposition of cs to contributions of
        p+, s, p-, and pz electron partial waves.
    '''

    sym_components = ['total', 'p+', 's', 'p-', 'pz']
    ne = len(energies)

    cs_all = [] 
    # 2*pi**3/ele_in
    prefactor = 2 * np.pi**3 / energies * phys_h0
    # conversion to angstroem^2
    prefactor = prefactor * phys_a0**2

    # calculate \sum_{i,j=1}^4 |T_ij|^2 = trace(T^*T * T), where
    #  T^*T is hermitian conjugate of T
    tmath = np.conjugate(np.transpose(tmat, axes=(0,2,1)))
    hlp = [np.trace(np.dot(tmath[i], tmat[i])) for i in range(ne)]
    hlp = np.array(hlp)
    # total cross section
    cs_all.append(prefactor * hlp.real)

    for isym in range(4):
        esym = sym_components[isym+1]

        hlp = [np.dot(np.conjugate(tmat[i,:,isym]), tmat[i,:,isym]) 
                for i in range(ne)]
        #pp = tmat[:,isym]
        #hlp = np.dot(np.conjugate(pp), pp)
        hlp = np.array(hlp)
        cs_all.append(prefactor * hlp.real)

    return cs_all # in ang^2


def save_one_harmonic_cs(vstate, data, output_dir):

    energies, eloss, cs = data
    vib_str = get_vib_state_save_string(vstate)
    filename = 'integral_cs.vf_' + vib_str + '.dt'

    filename = os.path.join(output_dir, filename)
    header = 'Integral cross section of vibrational excitations of CO2\n'
    header += 'VE (0,0,0,0) --> (ns,nt,nb,lb) = ' + vstate + '\n'
    header += 'electron energy loss (in eV) = '
    header += '%0.8f' % eloss + '\n'
    header += 'cross section is decomposed to contributions by the '
    header += 'symmetry of the incoming electron (p+, s, p-, pz)\n'
    header += 'electron energy (eV), total cross section (ang^2), '
    header += 'p+ cs (ang^2), s cs (ang^2), p- cs (ang^2), pz cs (ang^2)'

    print('Saving cs to vf = ' + vstate + ' to "{}"'.format(filename))

    data = np.column_stack((energies, cs[0], cs[1], cs[2], cs[3], cs[4]))
    np.savetxt(filename, data, header=header) 


def save_one_anharmonic_cs(vstate, data, output_dir):

    energies, eloss, cs, dominant_coefs, dominant_states = data

    filename = 'integral_cs.vf_' + vstate + '.dt'
    filename = os.path.join(output_dir, filename)
    header = 'Integral cross section of vibrational excitations of CO2\n'
    header += 'VE (0,0,0,0) --> ' + vstate + '\n'
    header += 'electron energy loss (in eV) = '
    header += '%0.8f' % eloss + '\n'
    header += 'final vibrational state = ' + vstate + ' is given by expansion to '
    header += 'harmonic states:\n'
    header += str(dominant_states) + '\n'
    header += 'with coefficients:\n'
    header += str(dominant_coefs) + '\n'
    header += 'cross section is decomposed to contributions by the '
    header += 'symmetry of the incoming electron (p+, s, p-, pz)\n'
    header += 'electron energy (eV), total cross section (ang^2), '
    header += 'p+ cs (ang^2), s cs (ang^2), p- cs (ang^2), pz cs (ang^2)'

    print('Saving cs to vf = ' + vstate + ' to "{}"'.format(filename))

    data = np.column_stack((energies, cs[0], cs[1], cs[2], cs[3], cs[4]))
    np.savetxt(filename, data, header=header) 


def get_all_integral_cs():

    #dirs = [
    #        'run_model1.full.0.01eV-500-1.0eV.30-20-60.1.00e-03',
    #        'run_model1.full.1.0eV-200-1.6eV.30-20-80.1.00e-04',
    #        'run_model1.full.1.6eV-200-2.0eV.30-20-80.1.00e-03',
    #        'run_model1.full.2.0eV-150-2.5eV.30-20-100.dbi_prec.1.00e-03',
    #        'run_model1.full.2.5eV-150-3.0eV.30-20-100.dbi_prec.1.00e-03',
    #        'run_model1.full.3.0eV-100-3.5eV.35-25-120.dbi_prec.1.00e-03',
    #        'run_model1.full.3.5eV-100-4.0eV.35-25-120.dbi_prec.1.00e-03',
    #        'run_model1.full.4.0eV-30-4.2929eV.40-30-140.dbi_prec.1.00e-03',
    #        'run_model1.full.4.2929eV-70-5.0eV.40-30-140.dbi_prec.1.00e-03',
    #        ]

    dirs = [
            'run_model3.frozen_asym.0.001eV-500-1.0eV.30-1-60.1.00e-03',
            'run_model3.frozen_asym.1.0eV-400-2.0eV.30-1-80.dbi_prec.1.00e-03',
            'run_model3.frozen_asym.2.0eV-300-3.0eV.30-1-100.dbi_prec.1.00e-03',
            'run_model3.frozen_asym.3.0eV-200-4.0eV.35-1-120.dbi_prec.1.00e-03',
            'run_model3.frozen_asym.4.0eV-100-5.0eV.40-1-140.dbi_prec.1.00e-03',
            ]

    #main_dir = '/home/jdvor/projects/CO2/results/model1/full/tmatrices'
    main_dir = '/home/jdvor/projects/CO2/results/model3/frozen_asym/tmatrices'
    tmat_dirs = [os.path.join(main_dir, d) for d in dirs]

    energies, elosses, tmats = load_all_tmatrices(tmat_dirs)
    vib_states = tmats.keys()

    data = energies, elosses, tmats

    #main_output_dir = '/home/jdvor/projects/CO2/results/model1/full/integral_cs'
    main_output_dir = '/home/jdvor/projects/CO2/results/model3/frozen_asym/integral_cs'

    # harmonic final states
    fdtools.create_dir_if_not_exist(main_output_dir)
    output_dir = os.path.join(main_output_dir, 'harmonic_cs')
    fdtools.create_dir_if_not_exist(output_dir)

    settings = {}
    settings['output_dir'] = output_dir
    settings['save_cs'] = True

    ein, eloss, cs = calc_integral_harmonic_cs(data, settings)

   # # anharmonic final states
   # fdtools.create_dir_if_not_exist(main_output_dir)
   # output_dir = os.path.join(main_output_dir, 'anharmonic_cs')
   # fdtools.create_dir_if_not_exist(output_dir)

   # settings = {}
   # settings['coef_dir'] = './anharmonic_states_coefs'
   # settings['output_dir'] = output_dir
   # settings['save_cs'] = True

   # ein, eloss, cs = calc_integral_anharmonic_cs(data, settings)

   # for key in cs.keys():
   #     print('KEY = ', key)
   #     print(cs[key]['total'].keys())
   #     print()


def get_cross_sections(settings):

    main_tmat_dir = settings['main_tmat_dir']
    tmat_dirs = settings['tmat_dirs']
    output_dir = settings['output_dir']
    calc_int_harm_cs = settings['calc_int_harm_cs']

    tdirs = [os.path.join(main_tmat_dir, d) for d in tmat_dirs]

    # read all tmatrix files and return tmatrices and elosses for all energies
    energies, elosses, tmats = load_all_tmatrices(tdirs)
    vib_states = tmats.keys()

    # calculate integral harmonic cross sections


def get_anharmonic_integral_cs(main_output_dir, save_cs=False):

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

    energies, elosses, tmats = load_all_tmatrices(tmat_dirs)
    vib_states = tmats.keys()

    data = energies, elosses, tmats

    #main_output_dir = '/home/jdvor/projects/CO2/results/model1/full/integral_cs'

    # anharmonic final states
    fdtools.create_dir_if_not_exist(main_output_dir)
    output_dir = os.path.join(main_output_dir, 'anharmonic_cs')
    fdtools.create_dir_if_not_exist(output_dir)

    settings = {}
    settings['coef_dir'] = './anharmonic_states_coefs'
    settings['output_dir'] = output_dir
    settings['save_cs'] = save_cs

    ein, eloss, cs = calc_integral_anharmonic_cs(data, settings)

    for key in cs.keys():
        print('KEY = ', key)
        print(cs[key]['total'].keys())
        print()

    return ein, eloss, cs


if __name__ == '__main__':

    get_all_integral_cs()
