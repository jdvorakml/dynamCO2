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
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
import matplotlib.colors as colors
import colorcet
import generate_cross_sections as gen_cs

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


def plot_eloss_spectrum1(elosses, spectra, settings):
    '''
    Generate specific plot of eloss spectrum for comparison with
    M. Allan figures.
    '''

    use_tex = settings['use_tex']
    #model = settings['model']
    #variant = settings['variant']
    fwhm = settings['fwhm']
    ef = settings['ef']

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

    ax.xaxis.set_minor_locator(AutoMinorLocator(4))
    ax.yaxis.set_minor_locator(AutoMinorLocator(4))
    ax.xaxis.set_ticks_position('both')
    ax.yaxis.set_ticks_position('both')

    ax.set_yticks([], [])

    ax.set_xlabel('Electron energy loss (eV)')
    ax.set_ylabel('Eloss spectrum (arb. units)')
    title = 'Electron energy loss spectrum of CO$_2$ for fixed electron energy'
    ax.set_title(title)

    ax.set_xlim([-0.05, 0.4])

    # plot
    dashes = [4,2]
    label = r'$\epsilon_\mathrm{f} = 0.05$ eV'
    ax.plot(elosses[0], spectra[0], label=label)
    label = r'$\epsilon_\mathrm{f} = 3.8$ eV'
    ax.plot(elosses[1], spectra[1] + 250, label=label, dashes=dashes)

    def add_vib_label(e, state_label):
        y1 = 60
        y2 = 200
        y = y1 + 10
        de = 0.004
        ax.plot([e, e], [y1, y2], 'black', linewidth=0.8)
        ax.text(e + de, y, state_label, fontsize=8, rotation=90)

    add_vib_label(0.1102, gen_cs.get_vib_state_string(0,0,1,1))
    label = gen_cs.get_vib_state_string(1,0,0,0) + ', '
    label += gen_cs.get_vib_state_string(0,0,2,0)
    add_vib_label(0.2205, label)
    add_vib_label(0.3078, gen_cs.get_vib_state_string(0,1,0,0))
    label = gen_cs.get_vib_state_string(1,0,1,1) + ', '
    label += gen_cs.get_vib_state_string(0,0,3,1)
    add_vib_label(0.3307, label)

    ax.legend(frameon=False)

    if save:
        print('Saving spectrum to "{}"'.format(filename))
        fig.savefig(filename, bbox_inches='tight', dpi=300)
   
    if show:
        plt.show()
    plt.close()


def plot_eloss_spectrum2(eloss, spectrum, settings):
    '''
    Generate specific plot of eloss spectrum for comparison with
    M. Allan figures.
    '''

    use_tex = settings['use_tex']
    #model = settings['model']
    #variant = settings['variant']
    fwhm = settings['fwhm']
    ef = settings['ef']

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

    ax.xaxis.set_minor_locator(AutoMinorLocator(4))
    ax.yaxis.set_minor_locator(AutoMinorLocator(4))
    ax.xaxis.set_ticks_position('both')
    ax.yaxis.set_ticks_position('both')

    ax.set_yticks([], [])

    ax.set_xlabel('Electron energy loss (eV)')
    ax.set_ylabel('Eloss spectrum (arb. units)')
    title = 'Electron energy loss spectrum of CO$_2$ for fixed electron energy'
    ax.set_title(title)

    ax.set_xlim([-0.05, 1.0])
    ax.set_ylim([-5, 80])

    # plot
    label = r'$\epsilon_\mathrm{f} = 0.05$ eV'
    ax.text(0.82, 0.93, label, transform=ax.transAxes)

    dashes = [4,2]
    ax.plot(eloss, spectrum)

    def add_vib_label(e, state_label):
        y1 = 40
        y2 = 70
        y = y1 + 10
        de = 0.004
        ax.plot([e, e], [y1, y2], 'black', linewidth=0.6)
        ax.text(e + de, y, state_label, fontsize=6, rotation=90)

    add_vib_label(0.1102, gen_cs.get_vib_state_string(0,0,1,1))
    label = gen_cs.get_vib_state_string(1,0,0,0) + ', '
    label += gen_cs.get_vib_state_string(0,0,2,0)
    add_vib_label(0.2205, label)
    add_vib_label(0.3078, gen_cs.get_vib_state_string(0,1,0,0))
    label = gen_cs.get_vib_state_string(1,0,1,1) + ', '
    label += gen_cs.get_vib_state_string(0,0,3,1)
    add_vib_label(0.3307, label)
    add_vib_label(0.418, gen_cs.get_vib_state_string(0,1,1,1))
    label = gen_cs.get_vib_state_string(2,0,0,0) + ', '
    label += gen_cs.get_vib_state_string(1,0,2,0)
    add_vib_label(0.4409, label)

    label = gen_cs.get_vib_state_string(1,1,0,0) + ', '
    label += gen_cs.get_vib_state_string(0,1,2,0)
    add_vib_label(0.5282, label)
    add_vib_label(0.6155, gen_cs.get_vib_state_string(0,2,0,0))
    label = gen_cs.get_vib_state_string(3,0,0,0) + ', '
    label += gen_cs.get_vib_state_string(2,0,2,0)
    add_vib_label(0.6614, label)
    label = gen_cs.get_vib_state_string(4,0,0,0) + ', '
    label += gen_cs.get_vib_state_string(3,0,2,0)
    add_vib_label(0.8819, label)


    dy = 5
    f = 16
    e = 0.32
    mask = eloss > e
    eloss2 = eloss[mask]
    spectrum2 = spectrum[mask]
    ax.plot(eloss2, spectrum2 * f + dy)
    label = 'x16'
    ax.text(0.37, 6, label, color='C1')

    #ax.legend(frameon=False)

    if save:
        print('Saving spectrum to "{}"'.format(filename))
        fig.savefig(filename, bbox_inches='tight', dpi=300)
   
    if show:
        plt.show()
    plt.close()



def calculate_2D_spectrum(data, settings):
    '''
    Calculate electron energy loss 2D spectrum.
    '''

    # electron energies, eloss energies for all vib states, cross sections
    energies, elosses, cs_data = data

    vib_states_type = settings['vib_states_type']
    neloss = settings['neloss']
    fwhm_ein = settings['fwhm_ein']
    fwhm_eloss = settings['fwhm_eloss']

    print('Calculating 2D spectrum...')

    # first make list of different eloss energies(strings) and list 
    #  of vibrational states that belong to these energies
    eloss_energies = []
    states = []

    ndigits = 10
    for key in elosses:

        if vib_states_type == 'harmonic':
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

    ex = eloss_vector
    ey = energies

    return ex, ey, spectrum


def normalize_spectrum(ex, ey, spect, settings):
    '''
    Normalize 2D spectrum - log scale, saturation.
    '''

    saturation = settings['saturation']
    scale = settings['scale']
    lower_cutoff = settings['lower_cutoff']
    use_other_max = settings['use_other_max']
    other_max = settings['other_max']

    # normalization
    maxval = np.amax(spect)
    #print('Specrum max value = ', maxval)
    #maxpos = np.unravel_index(np.argmax(spectrum), spectrum.shape)
    if use_other_max:
        spect /= other_max
    else:
        spect /= maxval

    #print('norm max = ', np.amax(spect))
    
    # do not show lower triangle -> np.nan
    #triu_ind = np.triu_indices(spect.shape[0], k=-1, m=spect.shape[1])
    #spect[triu_ind] = np.nan

    def transform_interval(x, a, b):
        '''
        Transform value x from interval (a,b) to value from (0,1). 
        '''

        return (x - a) / (b - a)


    mask = spect == 0.0
    spect[mask] = np.nan

    if scale == 'log10': 
        spect = np.log10(spect)

        a = np.log10(lower_cutoff)
        b = np.nanmax(spect)

    mask = spect < a
    spect[mask] = np.nan
    
    # transform spectrum to interval (0,1) 
    if use_other_max:
        b = 0.0
        spect = transform_interval(spect, a, b)
    else:
        spect = transform_interval(spect, a, b)

    #print('a = ', a)
    #print('b = ', b)

    # saturation
    mask = spect > saturation
    spect[mask] = 1.0 #saturation
    spect[np.logical_not(mask)] /= saturation

    return ex, ey, spect, maxval
 


def plot_2Dspect(ex, ey, spectrum, settings):
    '''
    Plot 2D spectrum.
    '''

    use_tex = settings['use_tex']
    model = settings['model']
    variant = settings['variant']
    esym = settings['esym']
    vsym = settings['vsym']
    maxval = settings['maxval']
    fwhm_eloss = settings['fwhm_eloss']
    fwhm_ein = settings['fwhm_ein']
    lower_cutoff = settings['lower_cutoff']
    saturation = settings['saturation']
    use_other_max = settings['use_other_max']
    xy_limits = settings['xy_limits']

    save = settings['save_spectrum']
    filename = settings['spectrum_filename']
    show = settings['show_spectrum']

    if use_tex:
        if esym == 'all':
            esym_label = 'all'
        elif esym == 'p+':
            esym_label = r'$p_+$'
        elif esym == 'p-':
            esym_label = r'$p_-$'
        elif esym == 's':
            esym_label = r'$s$'
        elif esym == 'pz':
            esym_label = r'$p_\mathrm{z}$'
        else:
            esym_label = esym
    else:
        esym_label = esym

    if use_tex:
        if vsym == 'all':
            vsym_label = 'all'
        elif vsym == 'Sigma_g':
            vsym_label = r'$\Sigma_\mathrm{g}^+$'
            #vsym_label = r'\tiny{$\Sigma_\mathrm{g}^+$}'
        elif vsym == 'Sigma_u':
            vsym_label = r'$\Sigma_\mathrm{u}^+$'
        elif vsym == 'Pi_g':
            vsym_label = r'$\Pi_\mathrm{g}$'
        elif vsym == 'Pi_u':
            vsym_label = r'$\Pi_\mathrm{u}$'
        elif vsym == 'Delta_g':
            vsym_label = r'$\Delta_\mathrm{g}$'
        elif vsym == 'Delta_u':
            vsym_label = r'$\Delta_\mathrm{u}$'

        elif vsym == 'all_FR':
            vsym_label = r'FR all'
        elif vsym == 'Sigma_g_nt0':
            vsym_label = r'FR $\Sigma_\mathrm{g}^+,~n_\mathrm{t}=0$'
        elif vsym == 'Sigma_g_nt2':
            vsym_label = r'FR $\Sigma_\mathrm{g}^+,~n_\mathrm{t}=2$'
        elif vsym == 'Sigma_u_nt1':
            vsym_label = r'FR $\Sigma_\mathrm{u}^+,~n_\mathrm{t}=1$'
        elif vsym == 'Pi_u_nt0':
            vsym_label = r'FR $\Pi_\mathrm{u},~n_\mathrm{t}=0$'
        elif vsym == 'Pi_u_nt2':
            vsym_label = r'FR $\Pi_\mathrm{u},~n_\mathrm{t}=2$'
        elif vsym == 'Pi_g_nt1':
            vsym_label = r'FR $\Pi_\mathrm{g},~n_\mathrm{t}=1$'
        elif vsym == 'Delta_g_nt0':
            vsym_label = r'FR $\Delta_\mathrm{g},~n_\mathrm{t}=0$'
        elif vsym == 'Delta_g_nt2':
            vsym_label = r'FR $\Delta_\mathrm{g},~n_\mathrm{t}=2$'

        else:
            vsym_label = vsym

    else:
        vsym_label = vsym


    if variant == 'full':
        variant_label = 'full'
    elif variant == 'frozen_asym':
        variant_label = 'frozen asym'

    elif variant == 'frozen_bending_and_asym':
        variant_label = 'frozen bending and asym'

    elif variant == 'frozen_sym_and_asym':
        variant_label = 'frozen sym and asym'

    elif variant == 'frozen_asym_and_Sigma_state':
        variant_label = 'frozen asym and Sigma state'

    else: 
        variant_label = variant

    if use_tex:
        plt.rcParams['text.latex.preamble'] = [r'\usepackage{lmodern}', r'\usepackage{bm}']
        params = {'text.usetex' : True,
                'font.size' : 10,
                'font.family': 'serif',
                #'text.latex.unicode': True
                }
        plt.rcParams.update(params)
      

    X, Y = np.meshgrid(ex, ey)
    
    fig = plt.figure()
    ax = fig.add_subplot(111)

    if xy_limits == 'full':
        ax.set_xlim([-0.1 + ex[0], ex[-1]])
        ax.set_ylim([-0.1 + ey[0], ey[-1]])

    elif xy_limits == 'upper_part':
        ax.set_xlim([-0.1 + ex[0], ex[-1]])
        ax.set_ylim([2.8, ey[-1]])

    elif xy_limits == 'inset':
        ax.set_xlim([1.7, 2.1])
        ax.set_ylim([3.4, 4.1])

    ax.xaxis.set_minor_locator(AutoMinorLocator(4))
    ax.yaxis.set_minor_locator(AutoMinorLocator(4))
    ax.xaxis.set_ticks_position('both')
    ax.yaxis.set_ticks_position('both')

    ax.set_xlabel('Electron Energy Loss (eV)')
    ax.set_ylabel('Incident Electron Energy (eV)')

    title = r'2D VE spectrum of CO$_2$ - ' + model + ', ' + variant_label
    ax.set_title(title)

    # calculation info
    info = 'Electron symmetry = ' + esym_label
    #info += '\nVibrational symmetry = ' + vsym_label
    info += '\nVib symmetry = ' + vsym_label
    ax.text(0.47, 0.33, info, transform=ax.transAxes, fontsize=8, linespacing=1.2)
   
    if use_other_max:
        norm_label = 'wrt full'
    else:
        norm_label = 'independent'

    info = 'ELoss FWHM = ' + str(round(1000 * fwhm_eloss)) + ' meV'
    info += '\nEIncident FWHM = ' + str(round(1000 * fwhm_ein)) + ' meV'
    info += '\nSpectrum max = ' + str('%0.2e' % maxval)
    info += '\nNormalization = ' + norm_label
    info += '\nLower cut-off = ' + str('%0.1e' % lower_cutoff)
    info += '\nSaturation = ' + str('%0.1f' % saturation)
    ax.text(0.47, 0.08, info, transform=ax.transAxes, fontsize=8, linespacing=1.5)

     # colormap
    cm = colorcet.cm['linear_worb_100_25_c53']
    #cm = colorcet.cm['rainbow_bgyr_35_85_c73']
    #cm = colorcet.cm['bmy']

    im = ax.pcolormesh(X, Y, spectrum, cmap=cm, rasterized=True,
            vmin=0.0, vmax=1.0)
  
    # colorbar
    box = [0.82, 0.15, 0.02, 0.4]
    cbaxes = fig.add_axes(box)
    #cbaxes = inset_axes(ax, width='100%', height='100%', 
    #        bbox_to_anchor=box, bbox_transform=ax.transAxes)
    #cbaxes.yaxis.tick_left()
    cb = fig.colorbar(im, cax=cbaxes)
    #cb.ax.yaxis.set_ticks_position('left')
    cb.ax.tick_params(labelsize=8)
    cb.set_label('log$_{10}$(Spectrum) (arb. units)', labelpad=-41, fontsize=8)
    #fig.tight_layout()

    if save:
        print('Saving spectrum to "{}"'.format(filename))
        fig.savefig(filename, bbox_inches='tight', dpi=300)
   
    if show:
        plt.show()
    plt.close()


def plot_2Dspect_no_info(ex, ey, spectrum, settings):
    '''
    Plot 2D spectrum.
    '''

    use_tex = settings['use_tex']
    model = settings['model']
    variant = settings['variant']
    esym = settings['esym']
    vsym = settings['vsym']
    maxval = settings['maxval']
    fwhm_eloss = settings['fwhm_eloss']
    fwhm_ein = settings['fwhm_ein']
    lower_cutoff = settings['lower_cutoff']
    saturation = settings['saturation']
    use_other_max = settings['use_other_max']
    xy_limits = settings['xy_limits']

    save = settings['save_spectrum']
    filename = settings['spectrum_filename']
    show = settings['show_spectrum']

    if use_tex:
        if esym == 'all':
            esym_label = 'all'
        elif esym == 'p+':
            esym_label = r'$p_+$'
        elif esym == 'p-':
            esym_label = r'$p_-$'
        elif esym == 's':
            esym_label = r'$s$'
        elif esym == 'pz':
            esym_label = r'$p_\mathrm{z}$'
        else:
            esym_label = esym
    else:
        esym_label = esym

    if use_tex:
        if vsym == 'all':
            vsym_label = 'all'
        elif vsym == 'Sigma_g':
            vsym_label = r'$\Sigma_\mathrm{g}^+$'
            #vsym_label = r'\tiny{$\Sigma_\mathrm{g}^+$}'
        elif vsym == 'Sigma_u':
            vsym_label = r'$\Sigma_\mathrm{u}^+$'
        elif vsym == 'Pi_g':
            vsym_label = r'$\Pi_\mathrm{g}$'
        elif vsym == 'Pi_u':
            vsym_label = r'$\Pi_\mathrm{u}$'
        elif vsym == 'Delta_g':
            vsym_label = r'$\Delta_\mathrm{g}$'
        elif vsym == 'Delta_u':
            vsym_label = r'$\Delta_\mathrm{u}$'

        elif vsym == 'all_FR':
            vsym_label = r'FR all'
        elif vsym == 'Sigma_g_nt0':
            vsym_label = r'FR $\Sigma_\mathrm{g}^+,~n_\mathrm{t}=0$'
        elif vsym == 'Sigma_g_nt2':
            vsym_label = r'FR $\Sigma_\mathrm{g}^+,~n_\mathrm{t}=2$'
        elif vsym == 'Sigma_u_nt1':
            vsym_label = r'FR $\Sigma_\mathrm{u}^+,~n_\mathrm{t}=1$'
        elif vsym == 'Pi_u_nt0':
            vsym_label = r'FR $\Pi_\mathrm{u},~n_\mathrm{t}=0$'
        elif vsym == 'Pi_u_nt2':
            vsym_label = r'FR $\Pi_\mathrm{u},~n_\mathrm{t}=2$'
        elif vsym == 'Pi_g_nt1':
            vsym_label = r'FR $\Pi_\mathrm{g},~n_\mathrm{t}=1$'
        elif vsym == 'Delta_g_nt0':
            vsym_label = r'FR $\Delta_\mathrm{g},~n_\mathrm{t}=0$'
        elif vsym == 'Delta_g_nt2':
            vsym_label = r'FR $\Delta_\mathrm{g},~n_\mathrm{t}=2$'

        else:
            vsym_label = vsym

    else:
        vsym_label = vsym


    if variant == 'full':
        variant_label = 'full'
    elif variant == 'frozen_asym':
        variant_label = 'frozen asym'

    elif variant == 'frozen_bending_and_asym':
        variant_label = 'frozen bending and asym'

    elif variant == 'frozen_sym_and_asym':
        variant_label = 'frozen sym and asym'

    elif variant == 'frozen_asym_and_Sigma_state':
        variant_label = 'frozen asym and Sigma state'

    else: 
        variant_label = variant

    if use_tex:
        plt.rcParams['text.latex.preamble'] = [r'\usepackage{lmodern}', r'\usepackage{bm}']
        params = {'text.usetex' : True,
                'font.size' : 11,
                'font.family': 'serif',
                #'text.latex.unicode': True
                }
        plt.rcParams.update(params)
      

    X, Y = np.meshgrid(ex, ey)
   
    cm = 1.0 / 2.54
    #fig = plt.figure(figsize=(7.8*cm, 5.5*cm))
    fig = plt.figure()
    ax = fig.add_subplot(111)

    if xy_limits == 'full':
        ax.set_xlim([-0.1 + ex[0], ex[-1]])
        ax.set_ylim([-0.1 + ey[0], ey[-1]])

    elif xy_limits == 'upper_part':
        ax.set_xlim([-0.1 + ex[0], ex[-1]])
        ax.set_ylim([2.8, ey[-1]])

    elif xy_limits == 'inset':
        ax.set_xlim([1.7, 2.1])
        ax.set_ylim([3.4, 4.1])

    ax.xaxis.set_minor_locator(AutoMinorLocator(4))
    ax.yaxis.set_minor_locator(AutoMinorLocator(4))
    ax.xaxis.set_ticks_position('both')
    ax.yaxis.set_ticks_position('both')

    ax.set_xlabel('Electron Energy Loss (eV)')
    ax.set_ylabel('Incident Electron Energy (eV)')

    #title = r'2D VE spectrum of CO$_2$ - ' + model + ', ' + variant_label
    #ax.set_title(title)

    ## calculation info
    #info = 'Electron symmetry = ' + esym_label
    ##info += '\nVibrational symmetry = ' + vsym_label
    #info += '\nVib symmetry = ' + vsym_label
    #ax.text(0.47, 0.33, info, transform=ax.transAxes, fontsize=8, linespacing=1.2)
   
    #if use_other_max:
    #    norm_label = 'wrt full'
    #else:
    #    norm_label = 'independent'

    #info = 'ELoss FWHM = ' + str(round(1000 * fwhm_eloss)) + ' meV'
    #info += '\nEIncident FWHM = ' + str(round(1000 * fwhm_ein)) + ' meV'
    #info += '\nSpectrum max = ' + str('%0.2e' % maxval)
    #info += '\nNormalization = ' + norm_label
    #info += '\nLower cut-off = ' + str('%0.1e' % lower_cutoff)
    #info += '\nSaturation = ' + str('%0.1f' % saturation)
    #ax.text(0.47, 0.08, info, transform=ax.transAxes, fontsize=8, linespacing=1.5)

     # colormap
    cm = colorcet.cm['linear_worb_100_25_c53']
    #cm = colorcet.cm['rainbow_bgyr_35_85_c73']
    #cm = colorcet.cm['bmy']

    im = ax.pcolormesh(X, Y, spectrum, cmap=cm, rasterized=True,
            vmin=0.0, vmax=1.0)
  
    # colorbar
    box = [0.82, 0.15, 0.02, 0.4]
    cbaxes = fig.add_axes(box)
    #cbaxes = inset_axes(ax, width='100%', height='100%', 
    #        bbox_to_anchor=box, bbox_transform=ax.transAxes)
    #cbaxes.yaxis.tick_left()
    cb = fig.colorbar(im, cax=cbaxes)
    #cb.ax.yaxis.set_ticks_position('left')
    cb.ax.tick_params(labelsize=8)
    cb.set_label('log$_{10}$(Spectrum) (arb. units)', labelpad=-41, fontsize=8)
    #fig.tight_layout()

    if save:
        print('Saving spectrum to "{}"'.format(filename))
        fig.savefig(filename, bbox_inches='tight', dpi=300)
   
    if show:
        plt.show()
    plt.close()



def save_2D_spectrum(ex, ey, spect, settings):
    '''
    Save raw 2D spectrum - save eloss energies (x axis),
    incident energies (y axis), and pstrum values (z axis 
    represented by colormap).
    '''

    output_dir = settings['output_dir'] 
    eloss_filename = settings['eloss_filename']
    ein_filename = settings['ein_filename']
    spectrum_filename = settings['spectrum_filename']
    info_filename = settings['info_filename']
    fwhm_eloss = settings['fwhm_eloss']
    fwhm_ein = settings['fwhm_ein']

    print('Saving 2D spectrum to ')

    filename = os.path.join(output_dir, info_filename)
    print('  "{}"'.format(filename))
    with open(filename, 'w') as f:
        f.write('# 2D spectrum - calculation info\n')
        f.write('# eloss FWHM (in eV)\n')
        f.write('%0.4f' % fwhm_eloss + '\n')
        f.write('# ein FWHM (in eV)\n')
        f.write('%0.4f' % fwhm_ein + '\n')

    filename = os.path.join(output_dir, eloss_filename)
    print('  "{}"'.format(filename))
    header = 'Electron loss energies of 2D spectrum (in eV) - x axis'
    np.savetxt(filename, ex, header=header)

    filename = os.path.join(output_dir, ein_filename)
    print('  "{}"'.format(filename))
    header = 'Electron incident energies of 2D spectrum (in eV) - y axis'
    np.savetxt(filename, ey, header=header)

    filename = os.path.join(output_dir, spectrum_filename)
    print('  "{}"'.format(filename))
    header = '2D spectrum - z values'
    mat = np.matrix(spect)
    with open(filename, 'w') as f:
        i = 0
        for line in mat:
            if i == 0:
                np.savetxt(f, line, fmt='%.5e', header=header)
            else:
                np.savetxt(f, line, fmt='%.5e')

            i += 1


def load_2D_spectrum_from_files(settings):
    '''
    Load raw 2D spectrum from files - load eloss energies (x axis),
    incident energies (y axis), and pstrum values (z axis represented by 
    colormap).
    '''

    eloss_filename = settings['eloss_filename']
    ein_filename = settings['ein_filename']
    spectrum_filename = settings['spectrum_filename']
    info_filename = settings['info_filename']

    print('Loading 2D spectrum from ')
    print('  "{}"'.format(eloss_filename))
    print('  "{}"'.format(ein_filename))
    print('  "{}"'.format(spectrum_filename))
    print('  "{}"'.format(info_filename))

    ex = np.loadtxt(eloss_filename)
    ey = np.loadtxt(ein_filename)
    spectrum = np.loadtxt(spectrum_filename)

    with open(info_filename, 'r') as f:
        lines = f.readlines()
        fwhm_eloss = float(lines[2].strip())
        fwhm_ein = float(lines[4].strip())

    data = ex, ey, spectrum, fwhm_eloss, fwhm_ein
    return data


def get_2Dspect(data):

    settings = {}
    settings['neloss'] = 10000
    settings['fwhm_ein'] = 0.02 # in eV
    settings['fwhm_eloss'] = 0.02 # in eV
    settings['satur'] = 0.4
    settings['save_spect'] = False
    settings['spect_dir'] = '/home/jdvor/projects/CO2/results/model1'
    #settings['spect_dir'] = '/home/jdvor/projects/CO2/results/model2'
    settings['plot_spectrum'] = False
    settings['save_plot'] = False
    settings['show_plot'] = False

    ele, eloss, cs = data
    data = ele, eloss, cs['p+']

    ex, ey, spect = calculate_2D_spectrum(data, settings)

    plot_2Dspect(ex, ey, spect)


    save_settings = {}
    save_settings['output_dir'] = 'spect'
    save_settings['eloss_filename'] = 'eloss_energies.dt'
    save_settings['ein_filename'] = 'ein_energies.dt'
    save_settings['spectrum_filename'] = 'spectrum.dt'
    save_settings['info_filename'] = 'spectrum_info.dt'

    save_2D_spectrum(ex, ey, spect, save_settings)

    load_settings = {}
    load_settings['eloss_filename'] = 'spect/eloss_energies.dt'
    load_settings['ein_filename'] = 'spect/ein_energies.dt'
    load_settings['spectrum_filename'] = 'spect/spectrum.dt'

    ex, ey, spectrum = load_2D_spectrum_from_files(load_settings)

    plot_2Dspect(ex, ey, spectrum)


def collect_2D_spectrum(esyms, vsyms, data, save_dir, spect_settings):

    ein, eloss, cs = data

    variant = spect_settings['variant']

    save_settings = {}
    save_settings['output_dir'] = save_dir
    save_settings['eloss_filename'] = 'eloss_energies.dt'
    save_settings['ein_filename'] = 'ein_energies.dt'
    #save_settings['spectrum_filename'] = 'spectrum.dt'
    save_settings['info_filename'] = 'spectrum_info.dt'
    save_settings['fwhm_eloss'] = spect_settings['fwhm_eloss']
    save_settings['fwhm_ein'] = spect_settings['fwhm_ein']


   # sym_components = ['total', 'p+', 's', 'p-', 'pz']

   # if variant == 'full':
   #     vf_syms = ['all', 'Sigma_g', 'Sigma_u', 'Pi_g', 'Pi_u', 'Delta_g',
   #         'Delta_u']
   # elif variant == 'frozen_asym':
   #     vf_syms = ['all', 'Sigma_g', 'Pi_u', 'Delta_g']

   # elif variant == 'frozen_bending_and_asym':
   #     vf_syms = ['all']

   # elif variant == 'frozen_sym_and_asym':
   #     vf_syms = ['all', 'Sigma_g', 'Pi_u', 'Delta_g']

   # elif variant == 'frozen_asym_and_Sigma_state':
   #     vf_syms = ['all', 'Sigma_g', 'Pi_u', 'Delta_g']


    decomp_eloss, decomp_cs = gen_cs.decompose_cs_in_vf_syms(eloss, cs['total'])

    for esym in esyms:

        #data = eloss, ein, cs[esym]
        # decompose cs according to symmetries of final vib states
        decomp_eloss, decomp_cs = gen_cs.decompose_cs_in_vf_syms(eloss, cs[esym])

        for vsym in vsyms:

            data = ein, decomp_eloss[vsym], decomp_cs[vsym]

            print()
            print('Calculating 2D spectrum:')
            print('  electron symmetry = ', esym)
            print('  vf symmetry = ', vsym)
            print()
                   
            ex, ey, spect = calculate_2D_spectrum(data, spect_settings)

            fname = 'spectrum_' + esym + '_' + vsym + '.dt'
            save_settings['spectrum_filename'] = fname
            save_2D_spectrum(ex, ey, spect, save_settings)


def collect_anharmonic_2D_spectrum(esyms, vsyms, data, save_dir, spect_settings):

    ein, eloss_all, cs_all = data

    variant = spect_settings['variant']

    save_settings = {}
    save_settings['output_dir'] = save_dir
    save_settings['eloss_filename'] = 'eloss_energies.dt'
    save_settings['ein_filename'] = 'ein_energies.dt'
    #save_settings['spectrum_filename'] = 'spectrum.dt'
    save_settings['info_filename'] = 'spectrum_info.dt'
    save_settings['fwhm_eloss'] = spect_settings['fwhm_eloss']
    save_settings['fwhm_ein'] = spect_settings['fwhm_ein']


    #esyms = ['total', 'p+', 's', 'p-', 'pz']
    #vsyms = ['all_FR', 'Sigma_g_nt0', 'Sigma_g_nt2', 'Pi_u_nt0', 'Pi_u_nt2',
    #        'Delta_g_nt0', 'Delta_g_nt2', 'Sigma_u_nt1', 'Pi_g_nt1']

    for vsym in vsyms:

        eloss = eloss_all[vsym]
        for esym in esyms:

            cs = cs_all[vsym][esym]

            data = ein, eloss, cs

            print()
            print('Calculating anharmonic 2D spectrum:')
            print('  electron symmetry = ', esym)
            print('  vf symmetry = ', vsym)
            print()
                   
            ex, ey, spect = calculate_2D_spectrum(data, spect_settings)

            fname = 'spectrum_' + esym + '_' + vsym + '.dt'
            save_settings['spectrum_filename'] = fname
            save_2D_spectrum(ex, ey, spect, save_settings)

