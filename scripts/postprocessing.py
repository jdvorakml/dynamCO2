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

    settings['main_dir'] = '/home/jdvor/projects/CO2/results/model1/full'
    settings['cs_dir_name'] = 'cs'
    settings['save_cs'] = save_cs

    ele, eloss, cs = gen_cs.collect_cs(settings)

    return ele, eloss, cs


def get_cs_model1_frozen_asym(save_cs):

    settings = {}
    settings['model_dirs'] = [
            'run_model1.frozen_asym.0.001eV-500-1.0eV.30-1-60.1.00e-03',
            'run_model1.frozen_asym.1.0eV-200-1.5eV.30-1-80.1.00e-03',
            'run_model1.frozen_asym.1.5eV-200-2.0eV.30-1-80.dbi_prec.1.00e-03',
            'run_model1.frozen_asym.2.0eV-300-3.0eV.30-1-100.dbi_prec.1.00e-03',
            'run_model1.frozen_asym.3.0eV-200-4.0eV.35-1-120.dbi_prec.1.00e-03',
            'run_model1.frozen_asym.4.0eV-100-5.0eV.40-1-140.dbi_prec.1.00e-03',
            ]

    settings['main_dir'] = '/home/jdvor/projects/CO2/results/model1/frozen_asym'
    settings['cs_dir_name'] = 'cs'
    settings['save_cs'] = save_cs

    ele, eloss, cs = gen_cs.collect_cs(settings)

    return ele, eloss, cs


def get_cs_model1_frozen_bending_and_asym(save_cs):

    settings = {}
    settings['model_dirs'] = [
            'run_model1.frozen_bending_and_asym.0.001eV-500-1.0eV.30-1-1.1.00e-03',
            'run_model1.frozen_bending_and_asym.1.0eV-1000-3.0eV.30-1-1.1.00e-03',
            'run_model1.frozen_bending_and_asym.3.0eV-500-5.0eV.50-1-1.1.00e-03',
            ]

    settings['main_dir'] = '/home/jdvor/projects/CO2/results/model1/frozen_bending_and_asym'
    settings['cs_dir_name'] = 'cs'
    settings['save_cs'] = save_cs

    ele, eloss, cs = gen_cs.collect_cs(settings)

    return ele, eloss, cs


def get_cs_model1_frozen_sym_and_asym(save_cs):

    settings = {}
    settings['model_dirs'] = [
            'run_model1.frozen_sym_and_asym.0.001eV-500-1.0eV.1-1-60.1.00e-03',
            'run_model1.frozen_sym_and_asym.1.0eV-400-2.0eV.1-1-80.1.00e-03',
            'run_model1.frozen_sym_and_asym.2.0eV-300-3.0eV.1-1-100.dbi_prec.1.00e-03',
            'run_model1.frozen_sym_and_asym.3.0eV-200-4.0eV.1-1-120.dbi_prec.1.00e-03',
            'run_model1.frozen_sym_and_asym.4.0eV-200-5.0eV.1-1-140.dbi_prec.1.00e-03',
            ]

    settings['main_dir'] = '/home/jdvor/projects/CO2/results/model1/frozen_sym_and_asym'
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


def get_cs_model1_frozen_asym_and_Sigma_state(save_cs):

    settings = {}
    settings['model_dirs'] = [
            'run_model1.frozen_asym_and_Sigma_state.0.001eV-500-1.0eV.30-1-60.1.00e-03',
            'run_model1.frozen_asym_and_Sigma_state.1.0eV-200-1.5eV.30-1-80.1.00e-03',
            'run_model1.frozen_asym_and_Sigma_state.1.5eV-200-2.0eV.30-1-80.dbi_prec.1.00e-03',
            'run_model1.frozen_asym_and_Sigma_state.2.0eV-300-3.0eV.30-1-100.dbi_prec.1.00e-03',
            'run_model1.frozen_asym_and_Sigma_state.3.0eV-200-4.0eV.35-1-120.dbi_prec.1.00e-03',
            'run_model1.frozen_asym_and_Sigma_state.4.0eV-100-5.0eV.40-1-140.dbi_prec.1.00e-03',
            ]

    settings['main_dir'] = '/home/jdvor/projects/CO2/results/model1/frozen_asym_and_Sigma_state'
    settings['cs_dir_name'] = 'cs'
    settings['save_cs'] = save_cs

    ele, eloss, cs = gen_cs.collect_cs(settings)

    return ele, eloss, cs

def get_cs_model1_test(save_cs):

    settings = {}
    settings['model_dirs'] = [
            'run_model1.full.0.01eV-500-1.0eV.30-20-60.1.00e-03',
   #         'run_model1.full.1.0eV-200-1.6eV.30-20-80.1.00e-04',
   #         'run_model1.full.1.6eV-200-2.0eV.30-20-80.1.00e-03',
   #         'run_model1.full.2.0eV-150-2.5eV.30-20-100.dbi_prec.1.00e-03',
   #         'run_model1.full.2.5eV-150-3.0eV.30-20-100.dbi_prec.1.00e-03',
   #         'run_model1.full.3.0eV-100-3.5eV.35-25-120.dbi_prec.1.00e-03',
   #         'run_model1.full.3.5eV-100-4.0eV.35-25-120.dbi_prec.1.00e-03',
   #         'run_model1.full.4.0eV-30-4.2929eV.40-30-140.dbi_prec.1.00e-03',
   #         'run_model1.full.4.2929eV-70-5.0eV.40-30-140.dbi_prec.1.00e-03',
            ]

    settings['main_dir'] = '/home/jdvor/projects/CO2/results/model1/full'
    settings['cs_dir_name'] = 'cs'
    settings['save_cs'] = save_cs

    ele, eloss, cs = gen_cs.collect_cs(settings)

    return ele, eloss, cs



def spectra():

    model = 'model1'
    variant = 'full'
   
    calc_spect = False
    save_cs = False

    
    esyms = ['total', 'p+', 's', 'p-', 'pz']

    if variant == 'full':
        vf_syms = ['all', 'Sigma_g', 'Sigma_u', 'Pi_g', 'Pi_u', 'Delta_g',
            'Delta_u']
    elif variant == 'frozen_asym':
        vf_syms = ['all', 'Sigma_g', 'Pi_u', 'Delta_g']

    elif variant == 'frozen_bending_and_asym':
        vf_syms = ['all']

    elif variant == 'frozen_sym_and_asym':
        vf_syms = ['all', 'Sigma_g', 'Pi_u', 'Delta_g']

    elif variant == 'frozen_asym_and_Sigma_state':
        vf_syms = ['all', 'Sigma_g', 'Pi_u', 'Delta_g']


    #spect_dir = 'spect'
    if model == 'model1':
        if variant == 'full':
            spect_dir = '/home/jdvor/projects/CO2/results/model1/full/spectrum4'
        elif variant == 'frozen_asym':
            spect_dir = '/home/jdvor/projects/CO2/results/model1/frozen_asym/spectrum'
        elif variant == 'frozen_bending_and_asym':
            spect_dir = '/home/jdvor/projects/CO2/results/model1/frozen_bending_and_asym/spectrum'
        elif variant == 'frozen_sym_and_asym':
            spect_dir = '/home/jdvor/projects/CO2/results/model1/frozen_sym_and_asym/spectrum'
        elif variant == 'frozen_asym_and_Sigma_state':
            spect_dir = '/home/jdvor/projects/CO2/results/model1/frozen_asym_and_Sigma_state/spectrum'

    elif model == 'model2':
        spect_dir = '/home/jdvor/projects/CO2/results/model2/spectrum'

    fdtools.create_dir_if_not_exist(spect_dir)

    if calc_spect:
        if model == 'model1':
            if variant == 'full':
                data = get_cs_model1(save_cs=save_cs)
            elif variant == 'frozen_asym':
                data = get_cs_model1_frozen_asym(save_cs=save_cs)
            elif variant == 'frozen_bending_and_asym':
                data = get_cs_model1_frozen_bending_and_asym(save_cs=save_cs)
            elif variant == 'frozen_sym_and_asym':
                data = get_cs_model1_frozen_sym_and_asym(save_cs=save_cs)
            elif variant == 'frozen_asym_and_Sigma_state':
                data = get_cs_model1_frozen_asym_and_Sigma_state(save_cs=save_cs)

        elif model == 'model2':
            data = get_cs_model2(save_cs=save_cs)

        spect_settings = {}
        spect_settings['vib_states_type'] = 'harmonic'
        spect_settings['neloss'] = 10000
        spect_settings['fwhm_ein'] = 0.02 # in eV
        spect_settings['fwhm_eloss'] = 0.03 # in eV
        spect_settings['variant'] = variant

        gen_spectrum.collect_2D_spectrum(esyms, vf_syms, data, spect_dir,
                spect_settings)

        #raise SystemExit()

    # LOAD SPECTRUM from files
    norm_to_full_spectrum = True
    full_max = 0.0
    xy_limits = 'full' # full, upper_part, inset
    for esym in esyms:
        for vsym in vf_syms:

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
                if esym == 'total' and vsym == 'all':
                    norm_settings['use_other_max'] = False
                else:
                    norm_settings['use_other_max'] = True
            else:
                 norm_settings['use_other_max'] = False

            norm_settings['other_max'] = full_max

            ex, ey, spectrum, maxval = gen_spectrum.normalize_spectrum(ex, ey, 
                    spectrum, norm_settings)

            if esym == 'total' and vsym == 'all':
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
            fname += plot_settings['vsym'] + '.pdf'
            fname = os.path.join(output_dir, fname)
            fname = fdtools.create_new_filename(fname)
            plot_settings['spectrum_filename'] = fname
            plot_settings['save_spectrum'] = True
            plot_settings['show_spectrum'] = False

            gen_spectrum.plot_2Dspect(ex, ey, spectrum, plot_settings)


def nt_quanta():

    model = 'model1'
    variant = 'full'
   
    #spect_dir = 'spect'
    spect_dir = '/home/jdvor/projects/CO2/results/model1/full/spectrum3'

    fdtools.create_dir_if_not_exist(spect_dir)

    data = get_cs_model1(save_cs=False)

    ele, eloss, cs = data

    decomp_eloss, decomp_cs = gen_cs.decompose_cs_in_nt_quanta(eloss, cs['total'])

    norm_to_full_spectrum = True
    full_max = 0.0
    esym = 'total'
    vsym = 'all'

    for key in decomp_cs:
        
        spect_settings = {}
        spect_settings['neloss'] = 10000
        fwhm_ein = 0.02
        fwhm_eloss = 0.03
        spect_settings['fwhm_ein'] = fwhm_ein # in eV
        spect_settings['fwhm_eloss'] = fwhm_eloss # in eV
        spect_settings['variant'] = variant

        data = ele, decomp_eloss[key], decomp_cs[key]
        ex, ey, spectrum = gen_spectrum.calculate_2D_spectrum(data, spect_settings)

        # NORMALIZE SPECTRUM
        norm_settings = {}
        norm_settings['saturation'] = 0.8
        norm_settings['scale'] = 'log10'
        norm_settings['lower_cutoff'] = 1.0e-5

        if norm_to_full_spectrum:
            if key == 'all':
                norm_settings['use_other_max'] = False
            else:
                norm_settings['use_other_max'] = True
        else:
             norm_settings['use_other_max'] = False

        norm_settings['other_max'] = full_max

        ex, ey, spectrum, maxval = gen_spectrum.normalize_spectrum(ex, ey, 
                spectrum, norm_settings)

        if key == 'all':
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
        plot_settings['save_fig'] = True
        fname = 'spectrum_' + plot_settings['model'] + '_'
        fname += 'asym_quanta_' + key + '.pdf'
        fname = os.path.join(output_dir, fname)
        fname = fdtools.create_new_filename(fname)
        plot_settings['spectrum_filename'] = fname
        plot_settings['save_spectrum'] = True
        plot_settings['show_spectrum'] = False

        gen_spectrum.plot_2Dspect(ex, ey, spectrum, plot_settings)


        
def eloss_spectra():

    calc = False
    save_cs = False

    if calc:
        data = get_cs_model1(save_cs=save_cs)

        energies, eloss, cs = data
        data = energies, eloss, cs['total']

    settings = {}
    settings['emax'] = 5.0 # in eV
    settings['ef'] = 0.05 # in eV
    settings['neloss'] = 20000
    settings['fwhm'] = 0.007 # in eV
    settings['save_eloss_spect'] = True
    settings['spect_dir'] = 'spect'
    settings['plot_spectrum'] = False

    if calc:
        gen_spectrum.calc_eloss_spectrum(data, settings)

       # settings['ef'] = 3.8 # in eV
       # gen_spectrum.calc_eloss_spectrum(data, settings)

    
   # output_dir = 'spect'
   # filename = 'eloss_spectrum.pdf'
   # #filename = 'eloss_spectrum_ef3.8eV.pdf'
   # plot_settings = {}
   # plot_settings['use_tex'] = True
   # plot_settings['save'] = True
   # plot_settings['filename'] = os.path.join(output_dir, filename)
   # plot_settings['show'] = False
   # plot_settings['fwhm'] = 0.007 # in eV
   # plot_settings['ef'] = 0.05 # in eV

   # filename = os.path.join(output_dir, 'eloss_spectrum_ef0.05eV.emax4.95eV.dt')
   # eloss1, spect1 = np.loadtxt(filename, unpack=True)
   # filename = os.path.join(output_dir, 'eloss_spectrum_ef3.8eV.emax1.2eV.dt')
   # eloss2, spect2 = np.loadtxt(filename, unpack=True)

   # elosses = [eloss1, eloss2]
   # spectra = [spect1, spect2]
   # gen_spectrum.plot_eloss_spectrum1(elosses, spectra, plot_settings)


    output_dir = 'spect'
    filename = 'eloss_spectrum2.pdf'
    #filename = 'eloss_spectrum_ef3.8eV.pdf'
    plot_settings = {}
    plot_settings['use_tex'] = True
    plot_settings['save'] = True
    plot_settings['filename'] = os.path.join(output_dir, filename)
    plot_settings['show'] = False
    plot_settings['fwhm'] = 0.007 # in eV
    plot_settings['ef'] = 0.05 # in eV

    filename = os.path.join(output_dir, 'eloss_spectrum_ef0.05eV.emax4.95eV.dt')
    eloss, spect = np.loadtxt(filename, unpack=True)

    gen_spectrum.plot_eloss_spectrum2(eloss, spect, plot_settings)



def cs_plot():

    output_dir = 'cs_Sigma_state'
    fdtools.create_dir_if_not_exist(output_dir)

    cs_dir1 = '/home/jdvor/projects/CO2/results/model1/frozen_asym/cs'
    cs_dir2 = '/home/jdvor/projects/CO2/results/model1/frozen_asym_and_Sigma_state/cs'
    
    vib_states = []
    cs_files = []

    vib = gen_cs.get_vib_state_string(10,0,11,1)
    svib = gen_cs.get_vib_state_save_string(vib)
    fname = 'integral_cs.vf_' + svib + '.dt'
    cs_files.append(os.path.join(cs_dir1, fname))
    cs_files.append(os.path.join(cs_dir2, fname))

    vib_states.append(('with Sigma', vib))
    vib_states.append(('without Sigma', vib))

    filename = 'cs_vf_' + svib + '.pdf'
    settings = {}
    settings['use_tex'] = True
    settings['save'] = True
    settings['filename'] = os.path.join(output_dir, filename)
    settings['show'] = False

    gen_cs.plot_cs(vib_states, cs_files, settings)


def get_cs():

    settings = {}
    model_dir = 'run_model1.frozen_bending_and_asym.0.001eV-500-5.0eV.50-1-1.1.00e-03'
    #model_dir = 'run_model3.frozen_asym.0.0001eV-60-0.6eV.30-1-60.1.00e-03_10'
    #model_dir = 'run_model3.frozen_bending.0.0001eV-60-0.6eV.30-20-1.1.00e-03'
    main_dir = '/home/jdvor/projects/CO2/dynamics/dynamCO2/results'
    settings['tmat_dir'] = os.path.join(main_dir, model_dir, 'tmatrix')
    output_dir = os.path.join(main_dir, model_dir, 'cs')
    fdtools.create_dir_if_not_exist(output_dir)
    settings['output_dir'] = output_dir
    settings['save_cs'] = True

    ele, eloss, cs = gen_cs.calc_integral_cross_sections(settings)

    return ele, eloss, cs


def decompose():

    data = get_cs_model1_test(save_cs=False)
    ele, eloss, cs = data

    gen_cs.decompose_cs_in_vf_syms(eloss, cs['total'])


def polyad_cs():

    max_order = 22
    sym = 'Delta_g'

    output_dir = '/home/jdvor/projects/CO2/results/model1/figs/cs_polyads'
    cs_dir = '/home/jdvor/projects/CO2/results/model1/cs'
    fdtools.create_dir_if_not_exist(output_dir)

    polyads = gen_cs.get_polyad_vib_states(sym, max_order)
    print(polyads.keys())

    for key in polyads.keys():
        print(key)
        print(polyads[key])
        print()

   # data = get_cs_model1_test(save_cs=False)
   # ele, eloss, cs = data

   # polyad_eloss, polyad_cs = gen_cs.get_polyad_cs('Sigma_g', eloss, cs['total'])

   # print(polyad_eloss.keys())

   # for key in polyad_cs.keys():
   #     print(key)
   #     print(polyad_cs[key].keys())
   #     print()


    settings = {}
    settings['use_tex'] = True
    settings['sym'] = sym
    settings['cs_dir'] = cs_dir

    settings['save'] = True
    settings['show'] = False

    for i in range(1, max_order+1):
        polyad_order = i
        key = 'polyad_' + str(polyad_order)

        settings['polyad_order'] = polyad_order

        filename = 'cs_' + sym + '_polyad_' + str(polyad_order) + '.pdf'
        settings['filename'] = os.path.join(output_dir, filename)
   
        gen_cs.plot_polyad_cs(polyads[key], settings)


   
def main():

    spectra()
    #eloss_spectra()
    #cs_plot()

    #get_cs()
    #decompose()
    #polyad_cs()
    #nt_quanta()

    #gen_cs.get_sigma_g_polyads_cs()


if __name__ == '__main__':

    np.set_printoptions(precision=4, linewidth=120)

    main()

