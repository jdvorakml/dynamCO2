import sys
import os

if os.path.exists('/home/jdvorak'):
    sys.path.append('/home/jdvorak/projects/python_scripts')
if os.path.exists('/home/jdvor'):
    sys.path.append('/home/jdvor/projects/python_scripts')

import numpy as np
import scipy.interpolate
import fdtools

import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator
import colorcet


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
    output_dir = settings['output_dir']
    save_cs = settings['save_cs']

    print('Calculating integral cross sections...')
    print('  emin = ', emin, ' eV')
    print('  emax = ', emax, ' eV')
    print('  ne = ', ne)
    print('  directory with T-matrices = ', tmat_dir)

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
    print('number of final vib states = ', len(data))
    for key in data.keys():
        cs[key] = np.zeros_like(energies)
        elosses[key] = data[key][0] * phys_h0 # in eV

    # manually add Fermi dyad
    cs['fermi_1'] = np.zeros_like(energies)
    cs['fermi_2'] = np.zeros_like(energies)
    elosses['fermi_1'] = elosses['(1,0,0,0)']
    elosses['fermi_2'] = elosses['(1,0,0,0)']


    # cycle over initial energies
    for ie in range(1, ne+1):
        # initial electron energy
        ele_in = emin + (ie - 1) * (emax - emin) / (ne - 1)
        energies[ie-1] = ele_in
        # 2*pi**3/ele_in
        prefactor = 2 * np.pi**3 / ele_in * phys_h0
        # conversion to angstroem^2
        prefactor = prefactor * phys_a0**2

        # name of T-matrix file
        tmat_file = 'tmat.ei' + str('%0.4f' % ele_in) + 'eV.dt'
        tmat_file = os.path.join(tmat_dir, tmat_file)

        e_in, data = read_tmatrix_file(tmat_file)

        tmat_1000 = np.zeros((4,4), dtype=complex)
        tmat_0020 = np.zeros((4,4), dtype=complex)

        # cycle over final vib states
        for key in data.keys():
            if key not in cs.keys():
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
            cs[key][ie-1] = prefactor * hlp.real

        # Fermi dyad
        a = 0.763
        b = 0.647
        tmat_1 = a * tmat_1000 - b * tmat_0020
        tmat_2 = b * tmat_1000 + a * tmat_0020

        hlp = np.trace(np.dot(np.conjugate(np.transpose(tmat_1)), tmat_1))
        cs['fermi_1'][ie-1] = prefactor * hlp.real

        hlp = np.trace(np.dot(np.conjugate(np.transpose(tmat_2)), tmat_2))
        cs['fermi_2'][ie-1] = prefactor * hlp.real

    if save_cs:

        cs_dir = fdtools.create_dir_if_not_exist(output_dir)
        #dirname = 'cs_' + str(round(emin, 4)) + 'eV-'
        #dirname += str(ne) + '-' + str(round(emax, 4)) + 'eV'
        #cs_dir = os.path.join(output_dir, dirname)
        #cs_dir = fdtools.create_new_dir(cs_dir)
        print('Saving integral cross sections to directory "{}"'.format(cs_dir))

        for key in cs:
            if key == 'fermi_1' or key == 'fermi_2':
                filename = 'integral_cs.vf_' + key + '.dt'
            else:
                vib = get_vib_state_number(key)
                filename = 'integral_cs.vf_' + str(vib[0]) + '.' + str(vib[1])
                filename += '.' + str(vib[2]) + '.' + str(vib[3]) + '.dt'

            filename = os.path.join(cs_dir, filename)

            header = 'Integral cross section of vibrational excitations of CO2\n'
            header += 'VE (0,0,0,0) --> (ns,nt,nb,lb) = ' + key + '\n'
            header += 'electron energy loss (in eV) = '
            header += str(round(elosses[key], 8)) + '\n'
            header += 'T-matrix data: ' + os.path.abspath(tmat_dir) + '\n'
            header += 'electron energy (eV), integral cross section (ang^2)'

            print('Saving cs to vf = ' + key + 'to "{}"'.format(filename))
            np.savetxt(filename, np.column_stack((energies, cs[key])),
                    header=header) 

    print()

    return energies, elosses, cs # in eV, eV, angstrom^2


def save_cross_sections(data, output_dir):

    energies, elosses, cs = data

    cs_dir = fdtools.create_dir_if_not_exist(output_dir)
    #dirname = 'cs_' + str(round(emin, 4)) + 'eV-'
    #dirname += str(ne) + '-' + str(round(emax, 4)) + 'eV'
    #cs_dir = os.path.join(output_dir, dirname)
    #cs_dir = fdtools.create_new_dir(cs_dir)
    print('Saving integral cross sections to directory "{}"'.format(cs_dir))

    for key in cs:
        if key == 'fermi_1' or key == 'fermi_2':
            filename = 'integral_cs.vf_' + key + '.dt'
        else:
            vib = get_vib_state_number(key)
            filename = 'integral_cs.vf_' + str(vib[0]) + '.' + str(vib[1])
            filename += '.' + str(vib[2]) + '.' + str(vib[3]) + '.dt'

        filename = os.path.join(cs_dir, filename)

        header = 'Integral cross section of vibrational excitations of CO2\n'
        header += 'VE (0,0,0,0) --> (ns,nt,nb,lb) = ' + key + '\n'
        header += 'electron energy loss (in eV) = '
        header += str(round(elosses[key], 8)) + '\n'
        #header += 'T-matrix data: ' + os.path.abspath(tmat_dir) + '\n'
        header += 'electron energy (eV), integral cross section (ang^2)'

        print('Saving cs to vf = ' + key + 'to "{}"'.format(filename))
        np.savetxt(filename, np.column_stack((energies, cs[key])),
                header=header) 



def collect_cs():

    emins = [0.01, 1.0, 1.6, 2.0, 2.25, 2.5, 2.75]
    emaxs = [1.0, 1.6, 2.0, 2.25, 2.5, 2.75, 3.0]
    nes = [500, 200, 200, 50, 75, 50, 50]
    model_dirs = ['run_model1.full.0.01eV-500-1.0eV.30-20-60.1.00e-03',
            'run_model1.full.1.0eV-200-1.6eV.30-20-80.1.00e-04',
            'run_model1.full.1.6eV-200-2.0eV.30-20-80.1.00e-03',
            'run_model1.full.2.0eV-50-2.25eV.30-20-100.1.00e-03.sp',
            'run_model1.full.2.25eV-75-2.5eV.30-20-100.1.00e-03.sp',
            'run_model1.full.2.5eV-50-2.75eV.30-20-100.1.00e-03.sp',
            'run_model1.full.2.75eV-50-3.0eV.30-20-100.1.00e-03.sp']

    main_dir = '/home/jdvor/projects/CO2/results/model1'

    cs_dir = os.path.join(main_dir, 'cs')
    fdtools.create_dir_if_not_exist(cs_dir)
    output_dir = os.path.join(cs_dir, 'collect')
    fdtools.create_dir_if_not_exist(output_dir)
    save_cs = False

    settings = {}
    settings['save_cs'] = False
    settings['output_dir'] = '.'

    for i in range(len(emins)):
    #for i in range(2):

        settings['emin'] = emins[i]
        settings['emax'] = emaxs[i]
        settings['ne'] = nes[i]
        model_dir = model_dirs[i]
        tmat_dir = os.path.join(main_dir, 'tmatrices', model_dir, 'tmatrix')
        settings['tmat_dir'] = tmat_dir
    
        ele, eloss, cs = calc_integral_cross_sections(settings)

        
        if i == 0:
            col_ele = ele
            col_eloss = eloss
            col_cs = cs
        else:

            col_eloss = eloss

            pcs = np.zeros_like(col_ele)
            col_ele = np.concatenate((col_ele, ele[1:]))
        
            for key in cs:
                if key in col_cs:
                    col_cs[key] = np.concatenate((col_cs[key], cs[key][1:]))
                else:
                    col_cs[key] = np.concatenate((pcs, cs[key][1:]))


    data = col_ele, col_eloss, col_cs
    if save_cs:
        save_cross_sections(data, output_dir)

    return col_ele, col_eloss, col_cs


def calc_eloss_spectrum(data, settings):
    '''
    Calculate electron energy loss spectrum for fixed final electron
    energy ef.
    Spectrum at point eloss is given by 
        \sum_v cs_v(ei=eloss + ef) * delta(eloss - eloss_v), where
        cs_v is VE cross section 0 --> v,
        eloss_v = E_v - E0.
    Convolve spectrum with gaussian function - finite eloss resolution.
    '''

    # electron energies, eloss energies for all vib states, cross sections
    energies, elosses, cs_data = data

    emax = settings['emax']
    ef = settings['ef']
    neloss = settings['neloss']
    fwhm = settings['fwhm']
    save = settings['save_eloss_spect']
    output_dir = settings['spect_dir']
    plot = settings['plot_spectrum']


    print('Calculating electron energy loss spectrum for ef = ', ef,' eV...')

    # first make list of different eloss energies(strings) and list 
    #  of vibrational states that belong to these energies
    eloss_energies = []
    states = []

    ndigits = 10
    for key in elosses:
        if key[0] != '(':
            continue

        eloss_char = str(round(elosses[key], ndigits))
        if eloss_char in eloss_energies:
            ind = eloss_energies.index(eloss_char)
            states[ind].append(key)
        else:
            eloss_energies.append(eloss_char)
            states.append([key])

    print('number of different eloss energies = ', len(eloss_energies))
 
    # sort list of eloss energies (together with vib states) in 
    # ascending order 
    sorted_pairs = sorted(zip(eloss_energies, states))
    tuples = zip(*sorted_pairs)
    eloss_sorted, states_sorted = [list(x) for x in tuples]

    discrete_eloss = np.array(eloss_sorted, dtype=float)
    print('electron energy loss, vibrational states:')
    for i in range(len(states_sorted)):
        print(discrete_eloss[i] , states_sorted[i])

    # make eloss grid
    eloss_min = -0.05 # in eV
    # maximum eloss energy is based on maximum initial electron energy (emax)
    # and fixed ef
    eloss_max = emax - ef 
    eloss_vector = np.linspace(eloss_min, eloss_max, neloss)
    deloss = eloss_vector[1] - eloss_vector[0]

    # find indices of energies from vector of eloss energies that are closest
    # to the discrete eloss energies (= E_v - E0)
    max_error = 0.0
    eloss_indices = []
    for e in discrete_eloss:
        if e > eloss_max:
            continue
        ind = np.abs(eloss_vector - e).argmin()
        eloss_indices.append(ind)

        error = np.abs(eloss_vector[ind] - e)
        if error > max_error:
            max_error = error

    #print('deloss = ', deloss) 
    #print('max_error = ', max_error)

    # make discrete spectrum, i.e. spectrum is non-zero only at discrete
    # eloss energies ant its value is given by sum of cross sections 
    # evaluated at energy = eloss + ef, sum is over all vib states for that
    # particular eloss energy
    spectrum = np.zeros_like(eloss_vector)
    for i in range(len(eloss_indices)):
        ind = eloss_indices[i]

        # evaluate cross section at energy
        energy = eloss_vector[ind] + ef
        # all vib states for this eloss energy
        vib_states = states_sorted[i]
        cs_sum = 0.0
        for state in vib_states:
            cs = cs_data[state]
            f = scipy.interpolate.interp1d(energies, cs, kind='linear')
            cs_sum += f(energy)

        spectrum[ind] = cs_sum

    # Gaussian function for smearing of electron energy loss
    gsigm = fwhm * 0.5 / np.sqrt(2 * np.log(2.0))
    dx = (eloss_max - eloss_min) / neloss
    gx = np.arange(-4*gsigm, 4*gsigm, dx)
    gauss_loss = np.exp(-0.5*(gx/gsigm)**2) / gsigm / np.sqrt(2*np.pi)
    ngauss = len(gauss_loss)

    # smearing of electron loss energies - convolution of discrete spectrum
    # with gaussian
    m = ngauss // 2 - 1
    spectrum = np.convolve(spectrum, gauss_loss, mode='full')[m:m+neloss]

    if save:
        fdtools.create_dir_if_not_exist(output_dir)
        filename = 'eloss_spectrum_ef' + str(round(ef, 4)) + 'eV.emax'
        filename += str(round(eloss_max, 4)) + 'eV.dt'
        filename = os.path.join(output_dir, filename)
        print('Saving electron energy loss spectrum to "{}"'.format(
            os.path.abspath(filename)))

        header = 'Electron energy loss spectrum of CO2 for final electron '
        header += 'energy ef = ' + str(round(ef, ndigits)) + ' eV\n'
        header += 'convolution with Gaussian with FWHM = '
        header += str(round(fwhm, ndigits)) + ' eV\n'
        header += 'Overview of final vibrational states and their '
        header += 'eloss energies:\n'
        for i in range(len(states_sorted)):
            header += str(round(discrete_eloss[i], 4)) + ' eV, vib states: '
            header += str(states_sorted[i]) + '\n'

        header += '\n'
        header += 'electron energy loss (eV), spectrum (angstroem^2)'

        np.savetxt(filename, np.column_stack((eloss_vector, spectrum)),
                header=header)

    print()
       
    if plot:
        fig = plt.figure()
        ax = fig.add_subplot(111)
        ax.set_xlabel('Electron energy loss (eV)')
        ax.set_ylabel('Spectrum')
        title = 'Electron energy loss spectrum of CO2 for final electron '
        title += 'energy ' + str(round(ef, 4)) + ' eV'
        ax.set_title(title)
        ax.xaxis.set_minor_locator(AutoMinorLocator(4))
        ax.yaxis.set_minor_locator(AutoMinorLocator(4))
        ax.xaxis.set_ticks_position('both')
        ax.yaxis.set_ticks_position('both')
 
        ax.plot(eloss_vector, spectrum)
        plt.show()

    return eloss_vector, spectrum


def calculate_2D_spectrum(data, settings):
    '''
    Calculate electron energy loss 2D spectrum.
    '''

    # electron energies, eloss energies for all vib states, cross sections
    energies, elosses, cs_data = data

    neloss = settings['neloss']
    fwhm_ein = settings['fwhm_ein']
    fwhm_eloss = settings['fwhm_eloss']
    satur = settings['satur']
    save = settings['save_spect']
    output_dir = settings['spect_dir']
    plot = settings['plot_spectrum']
    save_plot = settings['save_plot']
    show_plot = settings['show_plot']

    print('Calculating 2D spectrum...')

    # first make list of different eloss energies(strings) and list 
    #  of vibrational states that belong to these energies
    eloss_energies = []
    states = []

    ndigits = 10
    for key in elosses:
        if key[0] != '(':
            continue

        eloss_char = str(round(elosses[key], ndigits))
        if eloss_char in eloss_energies:
            ind = eloss_energies.index(eloss_char)
            states[ind].append(key)
        else:
            eloss_energies.append(eloss_char)
            states.append([key])

    print('number of different eloss energies = ', len(eloss_energies))
 
    # sort list of eloss energies (together with vib states) in 
    # ascending order 
    sorted_pairs = sorted(zip(eloss_energies, states))
    tuples = zip(*sorted_pairs)
    eloss_sorted, states_sorted = [list(x) for x in tuples]

    discrete_eloss = np.array(eloss_sorted, dtype=float)
    print('electron energy loss, vibrational states:')
    for i in range(len(states_sorted)):
        print(discrete_eloss[i] , states_sorted[i])

    # make eloss grid
    eloss_min = -0.05 # in eV
    eloss_max = energies[-1]
    eloss_vector = np.linspace(eloss_min, eloss_max, neloss)
    deloss = eloss_vector[1] - eloss_vector[0]
    
    # find indices of energies from vector of eloss energies that are closest
    # to the discrete eloss energies (= E_v - E0)
    max_error = 0.0
    eloss_indices = []
    for e in discrete_eloss:
        if e > eloss_max:
            continue
        ind = np.abs(eloss_vector - e).argmin()
        eloss_indices.append(ind)

        error = np.abs(eloss_vector[ind] - e)
        if error > max_error:
            max_error = error

    print('deloss = ', deloss) 
    print('max_error = ', max_error)

    # make discrete spectrum, i.e. spectrum is non-zero only at discrete
    # eloss energies and its value is given by sum of cross sections, 
    # sum is over all vib states for that particular eloss energy
    spectrum = np.zeros((len(energies), neloss), dtype=float)
    for i in range(len(eloss_indices)):
        ind = eloss_indices[i]

        # all vib states for this eloss energy
        vib_states = states_sorted[i]
        cs_sum = np.zeros_like(energies)
        for state in vib_states:
            cs_sum += cs_data[state]

        spectrum[:,ind] = cs_sum

    # Gaussian function for smearing of electron energy loss
    gsigm = fwhm_eloss * 0.5 / np.sqrt(2 * np.log(2.0))
    dx = (eloss_max - eloss_min) / neloss
    gx = np.arange(-4*gsigm, 4*gsigm, dx)
    gauss_loss = np.exp(-0.5*(gx/gsigm)**2) / gsigm / np.sqrt(2*np.pi)
    ngauss = len(gauss_loss)

    # smearing of electron loss energies - convolution of discrete spectrum
    # with gaussian
    m = ngauss // 2 - 1
    for i in np.arange(len(energies)):
        spectrum[i,:] = np.convolve(spectrum[i,:], gauss_loss,
                mode='full')[m:m+neloss]

    # Gaussian function for smearing of incident electron energy
    gsigm = fwhm_ein * 0.5 / np.sqrt(2 * np.log(2.0))
    dx = (energies[-1] - energies[0]) / len(energies)
    gx = np.arange(-4*gsigm, 4*gsigm, dx)
    gauss_ein = np.exp(-0.5*(gx/gsigm)**2) / gsigm / np.sqrt(2*np.pi)
    ngauss = len(gauss_ein)

    # smearing of incident electron energies - convolution of discrete spectrum
    # with gaussian
    m = ngauss // 2 - 1
    for i in np.arange(neloss):
        spectrum[:,i] = np.convolve(spectrum[:,i], gauss_ein, 
                mode='full')[m:m+len(energies)]

    # normalization
    maxval = np.amax(spectrum)
    maxpos = np.unravel_index(np.argmax(spectrum), spectrum.shape)
    spectrum /= maxval
    
    # saturation
    mask = spectrum > satur
    spectrum[mask] = 1.0
    spectrum[np.logical_not(mask)] /= satur
    
    # convert spectrum in floats to integers
    #spect = np.zeros((len(energies), neloss), dtype=int)
    #spect = np.ceil(spectrum * 999)
    spect = spectrum

    ex = eloss_vector
    ey = energies


 #   if save:
 #       fdtools.create_dir_if_not_exist(output_dir)
 #       filename = 'eloss_spectrum_ef' + str(round(ef, 4)) + 'eV.emax'
 #       filename += str(round(eloss_max, 4)) + 'eV.dt'
 #       filename = os.path.join(output_dir, filename)
 #       print('Saving electron energy loss spectrum to "{}"'.format(
 #           os.path.abspath(filename)))

 #       header = 'Electron energy loss spectrum of CO2 for final electron '
 #       header += 'energy ef = ' + str(round(ef, ndigits)) + ' eV\n'
 #       header += 'convolution with Gaussian with FWHM = '
 #       header += str(round(fwhm, ndigits)) + ' eV\n'
 #       header += 'Overview of final vibrational states and their '
 #       header += 'eloss energies:\n'
 #       for i in range(len(states_sorted)):
 #           header += str(round(discrete_eloss[i], 4)) + ' eV, vib states: '
 #           header += str(states_sorted[i]) + '\n'

 #       header += '\n'
 #       header += 'electron energy loss (eV), spectrum (angstroem^2)'

 #       np.savetxt(filename, np.column_stack((eloss_vector, spectrum)),
 #               header=header)

 #   print()

       
    if plot:

        # do not show lower triangle -> np.nan
        #triu_ind = np.triu_indices(spect.shape[0], k=-1, m=spect.shape[1])
        #spect[triu_ind] = np.nan

        X, Y = np.meshgrid(ex, ey)

        fig = plt.figure()
        ax = fig.add_subplot(111)
        ax.set_xlim([-0.1 + ex[0], ex[-1]])
        ax.set_ylim([-0.1 + ey[0], ey[-1]])
        ax.set_xlabel('Electron Energy Loss (eV)')
        ax.set_ylabel('Incident Electron Energy (eV)')
        ax.xaxis.set_minor_locator(AutoMinorLocator(4))
        ax.yaxis.set_minor_locator(AutoMinorLocator(4))
        ax.xaxis.set_ticks_position('both')
        ax.yaxis.set_ticks_position('both')
       
        #colors = my_rainbow_colors()
        #cm = LinearSegmentedColormap.from_list('my_rainbow', colors, N=10000)
        cm = colorcet.cm["linear_worb_100_25_c53"]
        im = ax.pcolormesh(X, Y, spect, cmap=cm, rasterized=True)
 
        fig.colorbar(im)
        fig.tight_layout()

        if save_plot:
            filename = 'spectrum2D.pdf'
            filename = os.path.join(output_dir, filename)

            print('Saving plot of 2D spectrum to "{}"...'.format(
                os.path.abspath(filename)))
            plt.savefig(filename, bbox_inches='tight')
        
        if show_plot:
            plt.show()
        plt.close()


    return ex, ey, spect


def get_2Dspect():

    data = collect_cs()

    settings = {}
    settings['neloss'] = 1000
    settings['fwhm_ein'] = 0.01 # in eV
    settings['fwhm_eloss'] = 0.01 # in eV
    settings['satur'] = 0.7
    settings['save_spect'] = False
    settings['spect_dir'] = '/home/jdvor/projects/CO2/results/model1'
    settings['plot_spectrum'] = True
    settings['save_plot'] = True
    settings['show_plot'] = True

    calculate_2D_spectrum(data, settings)



def main():

    get_2Dspect()

    calc_cs = False
    settings = {}
    settings['emin'] = 2.0 # in eV
    settings['emax'] = 2.25  # in eV
    settings['ne'] = 50
    #settings['tmat_dir'] = '../runs/run_model2.full.0.001eV-500-1.0eV.30-20-60.1.00e-04/tmatrix'
    main_dir = '/home/jdvor/projects/CO2/results/model1'
    #model_dir = 'run_model1.full.0.01eV-500-1.0eV.30-20-60.1.00e-03'
    model_dir = 'run_model1.full.2.0eV-50-2.25eV.30-20-100.1.00e-03.sp'
    tmat_dir = os.path.join(main_dir, 'tmatrices', model_dir, 'tmatrix')
    settings['tmat_dir'] = tmat_dir
    settings['save_cs'] = True
    cs_dir = os.path.join(main_dir, 'cs')
    fdtools.create_dir_if_not_exist(cs_dir)
    settings['output_dir'] = os.path.join(cs_dir, model_dir)

    # calculate VE cross sections
    if calc_cs:
        data = calc_integral_cross_sections(settings)

    settings['ef'] = 0.05 # in eV
    settings['neloss'] = 20000
    settings['fwhm'] = 0.001 # in eV
    settings['save_eloss_spect'] = False
    settings['spect_dir'] = '../eloss_spectrum'
    settings['plot_spectrum'] = True

    # calculate electron energy loss spectrum
    #calc_eloss_spectrum(data, settings)


if __name__ == '__main__':

    np.set_printoptions(precision=4, linewidth=120)

    main()

