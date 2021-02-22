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


def get_cs_model1_test():

    settings = {}
    settings['emins'] = [0.01, 1.0] 
    settings['emaxs'] = [1.0, 1.6]
    settings['nes'] = [500, 200]
    settings['model_dirs'] = [
            'run_model1.full.0.01eV-500-1.0eV.30-20-60.1.00e-03',
            'run_model1.full.1.0eV-200-1.6eV.30-20-80.1.00e-04',
            ]

    settings['main_dir'] = '/home/jdvor/projects/CO2/results/model1'
    settings['cs_dir_name'] = 'cs_test'
    settings['save_cs'] = False

    ele, eloss, cs = gen_cs.collect_cs(settings)

    return ele, eloss, cs


    
def process():

  #  data = get_cs_model1(save_cs=False)

    spect_settings = {}
    spect_settings['neloss'] = 10000
    spect_settings['fwhm_ein'] = 0.02 # in eV
    spect_settings['fwhm_eloss'] = 0.03 # in eV

  #  save_dir = 'spect'
  #  gen_spectrum.collect_2D_spectrum(data, save_dir, spect_settings)

    #raise SystemExit()


    # LOAD SPECTRUM from files
    load_settings = {}
    load_settings['eloss_filename'] = 'spect/eloss_energies.dt'
    load_settings['ein_filename'] = 'spect/ein_energies.dt'
    load_settings['spectrum_filename'] = 'spect/spectrum_total.dt'

    ex, ey, spectrum = gen_spectrum.load_2D_spectrum_from_files(load_settings)

    # NORMALIZE SPECTRUM
    norm_settings = {}
    norm_settings['saturation'] = 1.0
    norm_settings['scale'] = 'log10'
    norm_settings['lower_cutoff'] = 1.0e-5

    ex, ey, spectrum = gen_spectrum.normalize_spectrum(ex, ey, spectrum,
            norm_settings)

    # PLOT
    plot_settings = {}
    plot_settings['use_tex'] = True
    plot_settings['model'] = 'model1'
    plot_settings['variant'] = 'full'
    plot_settings['syms'] = 'all'
    plot_settings['fwhm_eloss'] = spect_settings['fwhm_eloss']
    plot_settings['fwhm_ein'] = spect_settings['fwhm_ein']
    plot_settings['lower_cutoff'] = norm_settings['lower_cutoff']
    plot_settings['save_fig'] = True
    plot_settings['output_dir'] = 'spect'
    plot_settings['spectrum_filename'] = 'spectrum_m1_all.pdf'
    plot_settings['save_spectrum'] = True
    plot_settings['show_spectrum'] = False

    gen_spectrum.plot_2Dspect(ex, ey, spectrum, plot_settings)


def main():

#    get_2Dspect()

    process()

   # get_cs_model1()

 #   calc_cs = True
 #   settings = {}
 #   settings['emin'] = 2.0 # in eV
 #   settings['emax'] = 2.5  # in eV
 #   settings['ne'] = 150
 #   main_dir = '/home/jdvor/projects/CO2/results/model1'
 #   model_dir = 'run_model1.full.2.0eV-150-2.5eV.30-20-100.dbi_prec.1.00e-03'
 #   tmat_dir = os.path.join(main_dir, 'tmatrices', model_dir, 'tmatrix')
 #   settings['tmat_dir'] = tmat_dir
 #   settings['save_cs'] = True
 #   cs_dir = 'cs' #os.path.join(main_dir, 'cs')
 #   fdtools.create_dir_if_not_exist(cs_dir)
 #   settings['output_dir'] = 'cs' # os.path.join(cs_dir, model_dir)

 #   # calculate VE cross sections
 #   if calc_cs:
 #       data = calc_integral_cross_sections(settings)

 #   settings['ef'] = 0.05 # in eV
 #   settings['neloss'] = 20000
 #   settings['fwhm'] = 0.001 # in eV
 #   settings['save_eloss_spect'] = False
 #   settings['spect_dir'] = '../eloss_spectrum'
 #   settings['plot_spectrum'] = True

 #   # calculate electron energy loss spectrum
 #   #calc_eloss_spectrum(data, settings)


if __name__ == '__main__':

    np.set_printoptions(precision=4, linewidth=120)

    main()

