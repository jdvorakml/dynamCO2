import sys
import os

if os.path.exists('/home/jdvorak'):
    sys.path.append('/home/jdvorak/projects/python_scripts')
if os.path.exists('/home/jdvor'):
    sys.path.append('/home/jdvor/projects/python_scripts')

import numpy as np
import scipy.interpolate
import fdtools
import generate_cross_sections as gen_cs
import generate_spectrum as gen_spectrum


def get_cs_model1(save_cs):

    settings = {}
    settings['model_dirs'] = [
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

    settings['main_dir'] = '/home/jdvor/projects/CO2/results/model1'
    settings['cs_dir_name'] = 'cs'
    settings['save_cs'] = save_cs

    ele, eloss, cs = gen_cs.collect_cs(settings)

    return ele, eloss, cs


def get_cs_model2(save_cs):

    settings = {}
    settings['model_dirs'] = [
            'run_model2.full.0.001eV-500-1.0eV.30-20-60.1.00e-03',
            'run_model2.full.1.0eV-400-2.0eV.30-20-80.1.00e-03',
            'run_model2.full.2.0eV-150-2.5eV.30-20-100.dbi_prec.1.00e-03',
            'run_model2.full.2.5eV-150-3.0eV.30-20-100.dbi_prec.1.00e-03',
            'run_model2.full.3.0eV-100-3.5eV.30-20-120.dbi_prec.1.00e-03',
            'run_model2.full.3.5eV-100-4.0eV.35-25-120.dbi_prec.1.00e-03',
            'run_model2.full.4.0eV-100-5.0eV.40-30-140.dbi_prec.1.00e-03',
            ]

    settings['main_dir'] = '/home/jdvor/projects/CO2/results/model2'
    settings['cs_dir_name'] = 'cs'
    settings['save_cs'] = save_cs

    ele, eloss, cs = gen_cs.collect_cs(settings)

    return ele, eloss, cs


def process():

    
    calc_spect = False

    model = 'model1'
    spect_dir = 'spect'

    if calc_spect:
        if model == 'model1':
            data = get_cs_model1(save_cs=False)
        elif model == 'model2':
            data = get_cs_model1(save_cs=False)

        spect_settings = {}
        spect_settings['neloss'] = 10000
        spect_settings['fwhm_ein'] = 0.02 # in eV
        spect_settings['fwhm_eloss'] = 0.03 # in eV

        gen_spectrum.collect_2D_spectrum(data, spect_dir, spect_settings)

        raise SystemExit()

    # LOAD SPECTRUM from files
    sym = 's'
    load_settings = {}
    load_settings['eloss_filename'] = os.path.join(spect_dir, 
            'eloss_energies.dt')
    load_settings['ein_filename'] = os.path.join(spect_dir, 'ein_energies.dt')
    fname = 'spectrum_' + sym + '.dt'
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

    ex, ey, spectrum = gen_spectrum.normalize_spectrum(ex, ey, spectrum,
            norm_settings)

    # PLOT
    if sym == 'total':
        sym = 'all'

    output_dir = 'spect'
    plot_settings = {}
    plot_settings['use_tex'] = True
    plot_settings['model'] = model
    plot_settings['variant'] = 'full'
    plot_settings['syms'] = sym
    plot_settings['fwhm_eloss'] = fwhm_eloss
    plot_settings['fwhm_ein'] = fwhm_ein
    plot_settings['lower_cutoff'] = norm_settings['lower_cutoff']
    plot_settings['saturation'] = norm_settings['saturation']
    plot_settings['save_fig'] = True
    fname = 'spectrum_' + plot_settings['model'] + '_'
    fname += plot_settings['syms'] + '.pdf'
    fname = os.path.join(output_dir, fname)
    fname = fdtools.create_new_filename(fname)
    plot_settings['spectrum_filename'] = fname
    plot_settings['save_spectrum'] = True
    plot_settings['show_spectrum'] = False

    gen_spectrum.plot_2Dspect(ex, ey, spectrum, plot_settings)


def main():

    process()


if __name__ == '__main__':

    np.set_printoptions(precision=4, linewidth=120)

    main()

