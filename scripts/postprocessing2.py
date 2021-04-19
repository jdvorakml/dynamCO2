import sys
import os

if os.path.exists('/home/jdvorak'):
    sys.path.append('/home/jdvorak/projects/python_scripts')
if os.path.exists('/home/jdvor'):
    sys.path.append('/home/jdvor/projects/python_scripts')

import numpy as np
import scipy.interpolate
import matplotlib.pyplot as plt
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
import matplotlib.colors as colors
import colorcet
import fdtools
import generate_cross_sections_new as gen_cs_new
import generate_spectrum as gen_spectrum


def anharmonic_spectra():

    # ONLY model1 and full variant so far
    model = 'model1'
    variant = 'full'
   
    calc_spect = True
    save_cs = False

    main_output_dir = '/home/jdvor/projects/CO2/results/model1/full/integral_cs'

    spect_dir = '/home/jdvor/projects/CO2/results/model1/full/spectrum_FR_xfwhm_1meV'
    fdtools.create_dir_if_not_exist(spect_dir)

    #esyms = ['total', 'p+', 's', 'p-', 'pz']
    #vsyms = ['all_FR', 'Sigma_g_nt0', 'Sigma_g_nt2', 'Pi_u_nt0', 'Pi_u_nt2',
    #        'Delta_g_nt0', 'Delta_g_nt2', 'Sigma_u_nt1', 'Pi_g_nt1']

    esyms = ['total']
    vsyms = ['all_FR', 'Sigma_g_nt0', 'Pi_u_nt0']
    #vsyms = ['all_FR']


    if calc_spect:

        ein, eloss, cs = gen_cs_new.get_anharmonic_integral_cs(main_output_dir, 
                save_cs=save_cs)

        data = ein, eloss, cs

        spect_settings = {}
        spect_settings['vib_states_type'] = 'anharmonic'
        spect_settings['neloss'] = 25000
        spect_settings['fwhm_ein'] = 0.02 # in eV
        spect_settings['fwhm_eloss'] = 0.001 # in eV
        spect_settings['variant'] = variant

        gen_spectrum.collect_anharmonic_2D_spectrum(esyms, vsyms, data, 
                spect_dir, spect_settings)

        #raise SystemExit()

    # LOAD SPECTRUM from files
    norm_to_full_spectrum = True
    xy_limits = 'full' # full, upper_part, inset

    full_max = 0.0
    for esym in esyms:
        for vsym in vsyms:

            load_settings = {}
            load_settings['eloss_filename'] = os.path.join(spect_dir, 
                    'eloss_energies.dt')
            load_settings['ein_filename'] = os.path.join(spect_dir, 'ein_energies.dt')
            fname = 'spectrum_' + esym + '_' + vsym + '.dt'

            load_settings['spectrum_filename'] = os.path.join(spect_dir, fname)
            load_settings['info_filename'] = os.path.join(spect_dir,
                    'spectrum_info.dt')

            load_data = gen_spectrum.load_2D_spectrum_from_files(load_settings)
            ex, ey, spectrum, fwhm_eloss, fwhm_ein = load_data

            # NORMALIZE SPECTRUM
            norm_settings = {}
            norm_settings['saturation'] = 0.8
            norm_settings['scale'] = 'log10'
            norm_settings['lower_cutoff'] = 1.0e-5

            if norm_to_full_spectrum:
                if esym == 'total' and vsym == 'all_FR':
                    norm_settings['use_other_max'] = False
                else:
                    norm_settings['use_other_max'] = True
            else:
                 norm_settings['use_other_max'] = False

            norm_settings['other_max'] = full_max

            ex, ey, spectrum, maxval = gen_spectrum.normalize_spectrum(ex, ey, 
                    spectrum, norm_settings)

            if esym == 'total' and vsym == 'all_FR':
                full_max = maxval
 
            # PLOT

            output_dir = spect_dir
            plot_settings = {}
            plot_settings['use_tex'] = True
            plot_settings['model'] = model
            plot_settings['variant'] = variant

            if esym == 'total':
                sym = 'all'
            else:
                sym = esym
            plot_settings['esym'] = sym
            plot_settings['vsym'] = vsym
            plot_settings['maxval'] = maxval
            plot_settings['fwhm_eloss'] = fwhm_eloss
            plot_settings['fwhm_ein'] = fwhm_ein
            plot_settings['lower_cutoff'] = norm_settings['lower_cutoff']
            plot_settings['saturation'] = norm_settings['saturation']
            plot_settings['use_other_max'] = norm_settings['use_other_max']
            plot_settings['xy_limits'] = xy_limits
            plot_settings['save_fig'] = True
            fname = 'spectrum_' + plot_settings['model'] + '_'
            fname += plot_settings['esym'] + '_'
            fname += plot_settings['vsym']
            if xy_limits == 'full':
                fname += '.pdf'
            else:
                fname += '_' + xy_limits + '.pdf'

            fname = os.path.join(output_dir, fname)
            fname = fdtools.create_new_filename(fname)
            plot_settings['spectrum_filename'] = fname
            plot_settings['save_spectrum'] = True
            plot_settings['show_spectrum'] = False

            gen_spectrum.plot_2Dspect(ex, ey, spectrum, plot_settings)


def horizontal_1D_eloss_spectrum():

    
    #esyms = ['total', 'p+', 's', 'p-', 'pz']
    #vsyms = ['all_FR', 'Sigma_g_nt0', 'Sigma_g_nt2', 'Pi_u_nt0', 'Pi_u_nt2',
    #        'Delta_g_nt0', 'Delta_g_nt2', 'Sigma_u_nt1', 'Pi_g_nt1']

    esyms = ['total']
    vsyms = ['all_FR', 'Sigma_g_nt0', 'Pi_u_nt0']#, 'Delta_g_nt0', 'Sigma_u_nt1']


    main_dir = '/home/jdvor/projects/CO2/results/model1/full'
    output_dir = os.path.join(main_dir, 'horizontal_eloss_spectrum')
    fdtools.create_dir_if_not_exist(output_dir)
    xfwhms = [1, 2, 5, 10, 15, 20, 25, 30]
    eins = [3.2, 3.5, 3.8, 4.1]

    for fwhm in xfwhms:
        if fwhm == 30:
            dname = 'spectrum_FR'
        else:
            dname = 'spectrum_FR_xfwhm_' + str(fwhm) + 'meV'
        spect_dir = os.path.join(main_dir, dname)
        for esym in esyms:
            for vsym in vsyms:

                load_settings = {}
                load_settings['eloss_filename'] = os.path.join(spect_dir, 
                        'eloss_energies.dt')
                load_settings['ein_filename'] = os.path.join(spect_dir, 'ein_energies.dt')
                fname = 'spectrum_' + esym + '_' + vsym + '.dt'

                load_settings['spectrum_filename'] = os.path.join(spect_dir, fname)
                load_settings['info_filename'] = os.path.join(spect_dir,
                        'spectrum_info.dt')

                load_data = gen_spectrum.load_2D_spectrum_from_files(load_settings)
                ex, ey, spectrum, fwhm_eloss, fwhm_ein = load_data

                pp = [ex]
                for ein in eins:
                    ind = np.abs(ey - ein).argmin()
                    pp.append(spectrum[ind,:])

                header = '1D electron energy-loss spectrum for fixed incident'
                header += ' electron energy (horizontal cut of 2D spectrum)\n'
                header += ' FWHM in electron energy loss = ' + str(fwhm) 
                header += ' meV\n'
                header += 'eloss (eV)'

                for ein in eins:
                    header += ', spectrum for Ein = ' + '%0.4f' % ein + ' eV'

                fname2 = 'horizontal_1D_eloss_spectrum_xfwhm_' + str(fwhm)
                fname2 += 'meV_' + esym + '_' + vsym + '.dt'
                fname2 = os.path.join(output_dir, fname2)
                np.savetxt(fname2, np.column_stack(pp), header=header)

       #     print('INDEX = ', ind)
       #     plt.plot(ex, spectrum[ind,:], label=vsym)

       # plt.legend()
       # plt.show()



            

if __name__ == '__main__':

    np.set_printoptions(precision=4, linewidth=120)

    #anharmonic_spectra()
    horizontal_1D_eloss_spectrum()

