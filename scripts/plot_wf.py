import os
import sys
sys.path.append('../pylib')
sys.path.append('/home/jdvor/projects/python_scripts')

import numpy as np
import scipy.special
import scipy.interpolate
import scipy.integrate
import matplotlib.pyplot as plt
import matplotlib
import timeit
import colorcet
import fnmatch
from matplotlib.ticker import AutoMinorLocator
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
import matplotlib.widgets as wg

import libwf
import fdtools
import interact_legend_multi

phys_h0 = 27.2113961
phys_a0 = 0.52917706

# vibrational frequencies of V0
OMG_BEND = 0.004051
OMG_SYM = 2.0 * OMG_BEND
OMG_ASYM = 0.01131

# masses
MASS_C = 21874.66
MASS_0 = 29156.95
TOTAL_MASS = 2.0 * MASS_0 + MASS_C
REDUCED_MASS_1 = 0.5 * MASS_0
REDUCED_MASS_2 = 2.0 * MASS_C * MASS_0/TOTAL_MASS

# convertion factors to dimensioless normal coordinates
X0_SYM = 1.0 / np.sqrt(REDUCED_MASS_1 * OMG_SYM)
X0_BEND = 1.0 / np.sqrt(REDUCED_MASS_2 * OMG_BEND)
X0_ASYM = 1.0 / np.sqrt(REDUCED_MASS_2 * OMG_ASYM)

class WaveFunction:

    def __init__(self):

        self.ns = 0
        self.nt = 0
        self.nb = 0

        self.ele_in_eV = 0

        self.coefs = 0
        self.coefs_pp = 0
        self.coefs_s = 0
        self.coefs_pm = 0
        self.coefs_pz = 0


    def load_coefs_from_file(self, filename):

        ns, nt, nb = libwf.wf.load_wf_basis_size_from_file(filename)

        self.ns = ns
        self.nt = nt
        self.nb = nb
        print('Loading wf with basis size:')
        print('  ns = ', ns)
        print('  nt = ', nt)
        print('  nb = ', nb)

        self.coefs = np.zeros((ns, nt, nb, 5, 3), dtype=complex, order='F')
        self.coefs_pp = np.zeros((ns, nt, nb, 5, 3), dtype=complex, order='F')
        self.coefs_s = np.zeros((ns, nt, nb, 5, 3), dtype=complex, order='F')
        self.coefs_pm = np.zeros((ns, nt, nb, 5, 3), dtype=complex, order='F')
        self.coefs_pz = np.zeros((ns, nt, nb, 5, 3), dtype=complex, order='F')


        ele_in, self.coefs = libwf.wf.load_wf_from_file(filename, 
                self.ns, self.nt, self.nb)

        self.ele_in_eV = ele_in * phys_h0

        # extract symmetric parts 
        self.coefs_pp = libwf.wf.extract_sym_part_of_wf('p+', self.coefs, 
                self.ns, self.nt, self.nb)

        self.coefs_s = libwf.wf.extract_sym_part_of_wf('s', self.coefs, 
                self.ns, self.nt, self.nb)

        self.coefs_pm = libwf.wf.extract_sym_part_of_wf('p-', self.coefs, 
                self.ns, self.nt, self.nb)

        self.coefs_pz = libwf.wf.extract_sym_part_of_wf('pz', self.coefs, 
                self.ns, self.nt, self.nb)


    def eval(self, sym, d, xs, xt, xr, phi, s0=1.0, t0=1.0, r0=1.0):

        if sym == 'all':
            f = libwf.wf.vib_fn_expansion_x_repr(self.coefs[:,:,:,:,d], 
                    xs, xt, xr, phi, self.ns, self.nt, self.nb, s0, t0, r0)
        elif sym == 'p+':
            f = libwf.wf.vib_fn_expansion_x_repr(self.coefs_pp[:,:,:,:,d], 
                    xs, xt, xr, phi, self.ns, self.nt, self.nb, s0, t0, r0)
        elif sym == 's':
            f = libwf.wf.vib_fn_expansion_x_repr(self.coefs_s[:,:,:,:,d], 
                    xs, xt, xr, phi, self.ns, self.nt, self.nb, s0, t0, r0)
        elif sym == 'p-':
            f = libwf.wf.vib_fn_expansion_x_repr(self.coefs_pm[:,:,:,:,d], 
                    xs, xt, xr, phi, self.ns, self.nt, self.nb, s0, t0, r0)
        elif sym == 'pz':
            f = libwf.wf.vib_fn_expansion_x_repr(self.coefs_pz[:,:,:,:,d], 
                    xs, xt, xr, phi, self.ns, self.nt, self.nb, s0, t0, r0)
        else:
            print('WaveFunction.eval: Unknown sym!')

        return f


def V0(s, rho, t):

    v = 0.5 * OMG_SYM * s**2
    v += 0.5 * OMG_BEND * rho**2
    v += 0.5 * OMG_ASYM * t**2

    return v


def get_sym_bend_figs(psi_filename, output_dir):

    settings = {}
    settings['show'] = False
    settings['s1_min'] = -0.4
    settings['s1_max'] = 0.2
    settings['s2_min'] = 0.0
    settings['s2_max'] = 0.4
    settings['ns1'] = 40
    settings['ns2'] = 40
    settings['ns1_interp'] = 400
    settings['ns2_interp'] = 400

    settings['s3'] = 0.0

    plot_all = False
    plot_one = True

    # load wf coefs from file
    psi = WaveFunction()
    psi.load_coefs_from_file(psi_filename)

    dlabels = ['Pi+', 'Sigma', 'Pi-']
    syms = ['p+', 's', 'p-', 'pz']

    s3label = "%.2f" % settings['s3']
    elabel = '%.3f' % psi.ele_in_eV

    if plot_all:
        dirname = 'psi.S1S2_plane.e' + elabel + 'eV'
        dirname = os.path.join(output_dir, dirname)
        fdtools.create_dir_if_not_exist(dirname)

        for sym in syms:
            settings['sym'] = sym
            for d in range(3):
                settings['d'] = d
                dlabel = dlabels[d]
                # generate filename
                filename = 'fig_psi.S1S2_plane.S3_' + s3label + '.e' 
                filename += elabel + 'eV_' + sym + '_' + dlabel + '.pdf'
                settings['filename'] = os.path.join(dirname, filename)
    
                plot_sym_bend(psi, settings)

    if plot_one:
        settings['sym'] = 's'
        settings['d'] = 0
        filename = 'fig.pdf'
        settings['filename'] = os.path.join(output_dir, filename)

        plot_sym_bend(psi, settings)



def plot_sym_bend(psi, settings):

    show = settings['show']
    s1_min = settings['s1_min'] 
    s1_max = settings['s1_max'] 
    s2_min = settings['s2_min'] 
    s2_max = settings['s2_max'] 
    ns1 = settings['ns1'] 
    ns2 = settings['ns2'] 
    ns1_interp = settings['ns1_interp']
    ns2_interp = settings['ns2_interp']
    s3 = settings['s3']
    d = settings['d']
    sym = settings['sym']
    filename = settings['filename']

    s1_values = np.linspace(s1_min, s1_max, ns1)
    s2_values = np.linspace(s2_min, s2_max, ns2)

    t = s3 / X0_ASYM
    phi = 0.0

    dlabels = ['Pi+', 'Sigma', 'Pi-']
    dlabel = dlabels[d]
    s3label = "%.2f" % s3
    elabel = "%.3f" % psi.ele_in_eV 

    print('-' * 79)
    print('Plotting ' + dlabel + ' wf component of ' + sym + ' symmetry')
    print(' S1S2 section for S3 = ' + s3label)
    print('-' * 79)

    # return |psi(s, rho, t, phi)|^2
    def f(s, rho):
        
        p = ['sym', 'd', 's0', 't0', 'r0']
        f = np.vectorize(psi.eval, excluded=p)
        r = f(sym, d, s, t, rho, phi)
        
        return np.abs(r)**2

    x, y = np.meshgrid(s1_values, s2_values)
    s_values = x / X0_SYM
    rho_values = y / X0_BEND
    # wave function values on rectangular grid
    z = f(s_values, rho_values)

    # enhance image by interpolation
    #h = scipy.interpolate.interp2d(s_values, rho_values, z, kind='cubic')

    s1_values_interp = np.linspace(s1_min, s1_max, ns1_interp)
    s2_values_interp = np.linspace(s2_min, s2_max, ns2_interp)
    s_values_interp = s1_values_interp / X0_SYM
    rho_values_interp = s2_values_interp / X0_BEND
    #z_interp = h(s_values_interp, rho_values_interp)

    # normalize values to interval [0,1]
    zmax = np.amax(z)
    zmin = np.amin(z)
    #zmax = np.amax(z_interp)
    #zmin = np.amin(z_interp)
    #z_norm = z_interp / zmax

    # figure itself
    fig = plt.figure()
    ax = fig.add_subplot(111)

    ax.set_xlabel('Symmetric stretch normal coordinate S1 (bohr)')
    ax.set_ylabel('Bending normal coordinate S2 (bohr)')
    title = dlabel + ' discrete component of anionic wave function of ' + sym
    title += ' symmetry for electron energy ' + elabel + ' eV,\n'
    title += 'S1-S2 plane for S3 = ' + s3label + ' bohr, |wf|^2 max val = '
    title += "%.3e" % zmax
    ax.set_title(title, fontsize=8)
    #cm = colorcet.cm["linear_worb_100_25_c53"]
    #cm = colorcet.cm["coolwarm"]

    cm = colorcet.cm["linear_worb_100_25_c53"]
    normalize = matplotlib.colors.Normalize(vmin=0.0, vmax=1.0)
    #im = ax.pcolormesh(s1_values_interp, s2_values_interp, z_norm, 
    #        norm=normalize, cmap=cm, rasterized=True)

    im = ax.pcolormesh(s1_values, s2_values, z / z.max(), 
            norm=normalize, cmap=cm, rasterized=True)
    cbar = fig.colorbar(im)
    cbar.set_label('|wave function ' + dlabel + ' ' + sym + '|^2')

    # V0 contour plot
    v0_vect = np.vectorize(V0)
    xx, yy = np.meshgrid(s1_values_interp, s2_values_interp)
    v = v0_vect(xx / X0_SYM, yy / X0_BEND, t) * phys_h0
    levels = [0.1, 0.2, 0.4, 0.7, 1.0, 1.5, 2.0, 3.0]
    v0_contours = ax.contour(xx, yy, v, levels, colors='black')
    # label format
    fmt = r'%r eV'
    ax.clabel(v0_contours, fmt=fmt, inline=True)

    print('plot_sym_bend: Saving figure to "{}"'.format(filename))
    fig.savefig(filename, bbox_inches='tight')

    if show:
        plt.show()

    plt.close()


def get_sym_asym_figs(psi_filename, output_dir):

    settings = {}
    settings['show'] = False
    settings['s1_min'] = -0.5
    settings['s1_max'] = 0.3
    settings['s3_min'] = 0.0
    settings['s3_max'] = 0.3
    settings['ns1'] = 40
    settings['ns3'] = 40
    settings['ns1_interp'] = 200
    settings['ns3_interp'] = 200

    settings['s2'] = 0.0

    plot_all = True
    plot_one = False

    # load wf coefs from file
    psi = WaveFunction()
    psi.load_coefs_from_file(psi_filename)

    dlabels = ['Pi+', 'Sigma', 'Pi-']
    syms = ['p+', 's', 'p-', 'pz']

    s2label = "%.2f" % settings['s2']
    elabel = '%.3f' % psi.ele_in_eV

    if plot_all:
        dirname = 'psi.S1S3_plane.e' + elabel + 'eV'
        dirname = os.path.join(output_dir, dirname)
        fdtools.create_dir_if_not_exist(dirname)

        for sym in syms:
            settings['sym'] = sym
            for d in range(3):
                settings['d'] = d
                dlabel = dlabels[d]
                # generate filename
                filename = 'fig_psi.S1S3_plane.S2_' + s2label + '.e' 
                filename += elabel + 'eV_' + sym + '_' + dlabel + '.pdf'
                settings['filename'] = os.path.join(dirname, filename)
    
                plot_sym_asym(psi, settings)

    if plot_one:
        settings['sym'] = 'p+'
        settings['d'] = 0
        filename = 'fig.pdf'
        settings['filename'] = os.path.join(output_dir, filename)

        plot_sym_asym(psi, settings)


def plot_sym_asym(psi, settings):

    show = settings['show']
    s1_min = settings['s1_min'] 
    s1_max = settings['s1_max'] 
    s3_min = settings['s3_min'] 
    s3_max = settings['s3_max'] 
    ns1 = settings['ns1'] 
    ns3 = settings['ns3'] 
    ns1_interp = settings['ns1_interp']
    ns3_interp = settings['ns3_interp']
    s2 = settings['s2']
    d = settings['d']
    sym = settings['sym']
    filename = settings['filename']

    s1_values = np.linspace(s1_min, s1_max, ns1)
    s3_values = np.linspace(s3_min, s3_max, ns3)

    rho = s2 / X0_BEND
    phi = 0.0

    dlabels = ['Pi+', 'Sigma', 'Pi-']
    dlabel = dlabels[d]
    s2label = "%.2f" % s2
    elabel = "%.3f" % psi.ele_in_eV 

    print('-' * 79)
    print('Plotting ' + dlabel + ' wf component of ' + sym + ' symmetry')
    print(' S1S3 section for S2 = ' + s2label)
    print('-' * 79)

    # return |psi(s, rho, t, phi)|^2
    def f(s, t):
        
        p = ['sym', 'd', 's0', 't0', 'r0']
        f = np.vectorize(psi.eval, excluded=p)
        r = f(sym, d, s, t, rho, phi)
        
        return np.abs(r)**2

    x, y = np.meshgrid(s1_values, s3_values)
    s_values = x / X0_SYM
    t_values = y / X0_ASYM
    # wave function values on rectangular grid
    z = f(s_values, t_values)

    # enhance image by interpolation
    #h = scipy.interpolate.interp2d(s_values, t_values, z, kind='cubic')

    s1_values_interp = np.linspace(s1_min, s1_max, ns1_interp)
    s3_values_interp = np.linspace(s3_min, s3_max, ns3_interp)
    s_values_interp = s1_values_interp / X0_SYM
    t_values_interp = s3_values_interp / X0_ASYM
    #z_interp = h(s_values_interp, rho_values_interp)


    # normalize values to interval [0,1]
    zmax = np.amax(z)
    zmin = np.amin(z)
    #zmax = np.amax(z_interp)
    #zmin = np.amin(z_interp)
    #z_norm = z_interp / zmax

    # figure itself
    fig = plt.figure()
    ax = fig.add_subplot(111)

    ax.set_xlabel('Symmetric stretch normal coordinate S1 (bohr)')
    ax.set_ylabel('Asymmetric stretch normal coordinate S3 (bohr)')
    title = dlabel + ' discrete component of anionic wave function of ' + sym
    title += ' symmetry for electron energy ' + elabel + ' eV,\n'
    title += 'S1-S3 plane for S2 = ' + s2label + ' bohr, |wf|^2 max val = '
    title += "%.3e" % zmax
    ax.set_title(title, fontsize=8)
    #cm = colorcet.cm["linear_worb_100_25_c53"]
    #cm = colorcet.cm["coolwarm"]

    cm = colorcet.cm["linear_worb_100_25_c53"]
    normalize = matplotlib.colors.Normalize(vmin=0.0, vmax=1.0)
    #im = ax.pcolormesh(s1_values_interp, s2_values_interp, z_norm, 
    #        norm=normalize, cmap=cm, rasterized=True)

    im = ax.pcolormesh(s1_values, s3_values, z / z.max(), 
            norm=normalize, cmap=cm, rasterized=True)
    cbar = fig.colorbar(im)
    cbar.set_label('|wave function ' + dlabel + ' ' + sym + '|^2')

    # V0 contour plot
    v0_vect = np.vectorize(V0)
    xx, yy = np.meshgrid(s1_values_interp, s3_values_interp)
    v = v0_vect(xx / X0_SYM, rho, yy / X0_ASYM) * phys_h0
    levels = [0.1, 0.2, 0.4, 0.7, 1.0, 1.5, 2.0, 3.0]
    v0_contours = ax.contour(xx, yy, v, levels, colors='black')
    # label format
    fmt = r'%r eV'
    ax.clabel(v0_contours, fmt=fmt, inline=True)

    print('plot_sym_bend: Saving figure to "{}"'.format(filename))
    fig.savefig(filename, bbox_inches='tight')

    if show:
        plt.show()

    plt.close()




def test_psi_sym():

    ns = 30
    nt = 20
    nb = 60

    psi = WaveFunction(ns, nt, nb)
    psi.load_coefs_from_file('./../tmp2/run_model1.full.1.0eV-1-1.0eV.30-20-60.1.00e-03/wf/wf.ei1.0000eV.sym_all.dt')

    psi_s = WaveFunction(ns, nt, nb)
    psi_s.load_coefs_from_file('./../tmp2/run_model1.full.1.0eV-1-1.0eV.30-20-60.1.00e-03.s/wf/wf.ei1.0000eV.sym_s.dt')

    psi_pp = WaveFunction(ns, nt, nb)
    psi_pp.load_coefs_from_file('./../tmp2/run_model1.full.1.0eV-1-1.0eV.30-20-60.1.00e-03.p+/wf/wf.ei1.0000eV.sym_p+.dt')

    psi_pm = WaveFunction(ns, nt, nb)
    psi_pm.load_coefs_from_file('./../tmp2/run_model1.full.1.0eV-1-1.0eV.30-20-60.1.00e-03.p-/wf/wf.ei1.0000eV.sym_p-.dt')

    psi_pz = WaveFunction(ns, nt, nb)
    psi_pz.load_coefs_from_file('./../tmp2/run_model1.full.1.0eV-1-1.0eV.30-20-60.1.00e-03.pz/wf/wf.ei1.0000eV.sym_pz.dt')

    psi_p = WaveFunction(ns, nt, nb)
    psi_p.load_coefs_from_file('./../tmp2/run_model1.full.1.0eV-1-1.0eV.30-20-60.1.00e-03.p/wf/wf.ei1.0000eV.sym_p.dt')

    psi_sp = WaveFunction(ns, nt, nb)
    psi_sp.load_coefs_from_file('./../tmp2/run_model1.full.1.0eV-1-1.0eV.30-20-60.1.00e-03.sp/wf/wf.ei1.0000eV.sym_sp.dt')


    print('-' * 60)
    print('Psi - all syms')
    print('p+')
    print(np.sum(psi.coefs_pp[:,:,:,:,0]))
    print(np.sum(psi.coefs_pp[:,:,:,:,1]))
    print(np.sum(psi.coefs_pp[:,:,:,:,2]))
    print('s')
    print(np.sum(psi.coefs_s[:,:,:,:,0]))
    print(np.sum(psi.coefs_s[:,:,:,:,1]))
    print(np.sum(psi.coefs_s[:,:,:,:,2]))
    print('p-')
    print(np.sum(psi.coefs_pm[:,:,:,:,0]))
    print(np.sum(psi.coefs_pm[:,:,:,:,1]))
    print(np.sum(psi.coefs_pm[:,:,:,:,2]))
    print('pz')
    print(np.sum(psi.coefs_pz[:,:,:,:,0]))
    print(np.sum(psi.coefs_pz[:,:,:,:,1]))
    print(np.sum(psi.coefs_pz[:,:,:,:,2]))

    print('-' * 60)
    print('Psi - s sym')
    print('p+')
    print(np.sum(psi_s.coefs_pp[:,:,:,:,0]))
    print(np.sum(psi_s.coefs_pp[:,:,:,:,1]))
    print(np.sum(psi_s.coefs_pp[:,:,:,:,2]))
    print('s')
    print(np.sum(psi_s.coefs_s[:,:,:,:,0]))
    print(np.sum(psi_s.coefs_s[:,:,:,:,1]))
    print(np.sum(psi_s.coefs_s[:,:,:,:,2]))
    print('p-')
    print(np.sum(psi_s.coefs_pm[:,:,:,:,0]))
    print(np.sum(psi_s.coefs_pm[:,:,:,:,1]))
    print(np.sum(psi_s.coefs_pm[:,:,:,:,2]))
    print('pz')
    print(np.sum(psi_s.coefs_pz[:,:,:,:,0]))
    print(np.sum(psi_s.coefs_pz[:,:,:,:,1]))
    print(np.sum(psi_s.coefs_pz[:,:,:,:,2]))

    print('-' * 60)
    print('Psi - p+ sym')
    print('p+')
    print(np.sum(psi_pp.coefs_pp[:,:,:,:,0]))
    print(np.sum(psi_pp.coefs_pp[:,:,:,:,1]))
    print(np.sum(psi_pp.coefs_pp[:,:,:,:,2]))
    print('s')
    print(np.sum(psi_pp.coefs_s[:,:,:,:,0]))
    print(np.sum(psi_pp.coefs_s[:,:,:,:,1]))
    print(np.sum(psi_pp.coefs_s[:,:,:,:,2]))
    print('p-')
    print(np.sum(psi_pp.coefs_pm[:,:,:,:,0]))
    print(np.sum(psi_pp.coefs_pm[:,:,:,:,1]))
    print(np.sum(psi_pp.coefs_pm[:,:,:,:,2]))
    print('pz')
    print(np.sum(psi_pp.coefs_pz[:,:,:,:,0]))
    print(np.sum(psi_pp.coefs_pz[:,:,:,:,1]))
    print(np.sum(psi_pp.coefs_pz[:,:,:,:,2]))

    print('-' * 60)
    print('Psi - p- sym')
    print('p+')
    print(np.sum(psi_pm.coefs_pp[:,:,:,:,0]))
    print(np.sum(psi_pm.coefs_pp[:,:,:,:,1]))
    print(np.sum(psi_pm.coefs_pp[:,:,:,:,2]))
    print('s')
    print(np.sum(psi_pm.coefs_s[:,:,:,:,0]))
    print(np.sum(psi_pm.coefs_s[:,:,:,:,1]))
    print(np.sum(psi_pm.coefs_s[:,:,:,:,2]))
    print('p-')
    print(np.sum(psi_pm.coefs_pm[:,:,:,:,0]))
    print(np.sum(psi_pm.coefs_pm[:,:,:,:,1]))
    print(np.sum(psi_pm.coefs_pm[:,:,:,:,2]))
    print('pz')
    print(np.sum(psi_pm.coefs_pz[:,:,:,:,0]))
    print(np.sum(psi_pm.coefs_pz[:,:,:,:,1]))
    print(np.sum(psi_pm.coefs_pz[:,:,:,:,2]))

    print('-' * 60)
    print('Psi - pz sym')
    print('p+')
    print(np.sum(psi_pz.coefs_pp[:,:,:,:,0]))
    print(np.sum(psi_pz.coefs_pp[:,:,:,:,1]))
    print(np.sum(psi_pz.coefs_pp[:,:,:,:,2]))
    print('s')
    print(np.sum(psi_pz.coefs_s[:,:,:,:,0]))
    print(np.sum(psi_pz.coefs_s[:,:,:,:,1]))
    print(np.sum(psi_pz.coefs_s[:,:,:,:,2]))
    print('p-')
    print(np.sum(psi_pz.coefs_pm[:,:,:,:,0]))
    print(np.sum(psi_pz.coefs_pm[:,:,:,:,1]))
    print(np.sum(psi_pz.coefs_pm[:,:,:,:,2]))
    print('pz')
    print(np.sum(psi_pz.coefs_pz[:,:,:,:,0]))
    print(np.sum(psi_pz.coefs_pz[:,:,:,:,1]))
    print(np.sum(psi_pz.coefs_pz[:,:,:,:,2]))

    print('-' * 60)
    print('Psi - p syms')
    print('p+')
    print(np.sum(psi_p.coefs_pp[:,:,:,:,0]))
    print(np.sum(psi_p.coefs_pp[:,:,:,:,1]))
    print(np.sum(psi_p.coefs_pp[:,:,:,:,2]))
    print('s')
    print(np.sum(psi_p.coefs_s[:,:,:,:,0]))
    print(np.sum(psi_p.coefs_s[:,:,:,:,1]))
    print(np.sum(psi_p.coefs_s[:,:,:,:,2]))
    print('p-')
    print(np.sum(psi_p.coefs_pm[:,:,:,:,0]))
    print(np.sum(psi_p.coefs_pm[:,:,:,:,1]))
    print(np.sum(psi_p.coefs_pm[:,:,:,:,2]))
    print('pz')
    print(np.sum(psi_p.coefs_pz[:,:,:,:,0]))
    print(np.sum(psi_p.coefs_pz[:,:,:,:,1]))
    print(np.sum(psi_p.coefs_pz[:,:,:,:,2]))

    print('-' * 60)
    print('Psi - sp syms')
    print('p+')
    print(np.sum(psi_sp.coefs_pp[:,:,:,:,0]))
    print(np.sum(psi_sp.coefs_pp[:,:,:,:,1]))
    print(np.sum(psi_sp.coefs_pp[:,:,:,:,2]))
    print('s')
    print(np.sum(psi_sp.coefs_s[:,:,:,:,0]))
    print(np.sum(psi_sp.coefs_s[:,:,:,:,1]))
    print(np.sum(psi_sp.coefs_s[:,:,:,:,2]))
    print('p-')
    print(np.sum(psi_sp.coefs_pm[:,:,:,:,0]))
    print(np.sum(psi_sp.coefs_pm[:,:,:,:,1]))
    print(np.sum(psi_sp.coefs_pm[:,:,:,:,2]))
    print('pz')
    print(np.sum(psi_sp.coefs_pz[:,:,:,:,0]))
    print(np.sum(psi_sp.coefs_pz[:,:,:,:,1]))
    print(np.sum(psi_sp.coefs_pz[:,:,:,:,2]))



def sym_stretch_1d():

    dirname = 'wf'
    fname = './wf/wf.ei5.0000eV.sym_all.dt'
    #fname = './wf/wf.ei1.0015eV.sym_all.dt'
    psi = WaveFunction()
    psi.load_coefs_from_file(fname)

    sym = 'p+'
    d = 0
    xs = np.linspace(-1.0, 1.0, 500)
    xt = 0.0
    xr = 0.0
    phi = 0.0

    y = []
    z = []
    for x in xs:
        y.append(psi.eval(sym, d, x, xt, xr, phi, s0=X0_SYM))
        z.append(libwf.wf.lho_basis_fn(10, x, x0=X0_SYM))

    y = np.array(y, dtype=complex)
    z = np.array(z, dtype=float)

    x = xs[::-1]
    y = y[::-1]
    z = z[::-1]

    plt.plot(xs, y.real)
    plt.plot(xs, y.imag)
    plt.plot(xs, np.abs(y)**2)
    plt.plot(xs, z)

    plt.show()


def cs_overlaps_1d():

    dirname = 'wf'
    output_dir = 'overlaps'

    sym = 'p+'
    d = 0
    xt = 0.0
    xr = 0.0
    phi = 0.0

    nvf = 23

    # search for wf files 
    print('Wf directory = {}'.format(dirname))
    energies = []
    for f in os.listdir(dirname):
        if fnmatch.fnmatch(f, 'wf.ei*eV.sym_all.dt'):
            # extract initial electron energy from filename
            s = f.replace('eV.sym_all.dt', '')
            e = s.replace('wf.ei', '')
            energies.append(float(e))

    # sort energies in ascending order
    energies.sort()
    ne = len(energies)
    emin = energies[0]
    emax = energies[-1]

    print('  number of Wf files = ', ne)
    print('  emin = ', emin, ' eV')
    print('  emax = ', emax, ' eV')

    for vf in range(nvf):
        mcs = []
        for e in energies:
            fname = 'wf.ei' + '%.4f' % e + 'eV.sym_all.dt'
            fname = os.path.join(dirname, fname)
            wf = WaveFunction()
            wf.load_coefs_from_file(fname)

            def psi(x):
                return wf.eval(sym, d, x, xt, xr, phi, s0=X0_SYM)

            def vib(x):
                return libwf.wf.lho_basis_fn(vf, x, x0=X0_SYM)

            def fr(x):

                return np.real(psi(x) * vib(x))

            def fi(x):

                return np.imag(psi(x) * vib(x))

            rtmat = scipy.integrate.quad(fr, -np.inf, np.inf)
            itmat = scipy.integrate.quad(fi, -np.inf, np.inf)
            tmat = rtmat[0] + 1j * itmat[0]

            #prefactor = 2.0 * np.pi**3 / e * phys_h0 * phys_a0**2
            #mcs.append(prefactor * np.abs(tmat)**2)
            mcs.append(np.abs(tmat)**2)
            print()

        fname = 'overlap_vf' + str(vf) + '.dt'
        fname = os.path.join(output_dir, fname)
        header = 'model 1 - 1D sym stretch\n'
        header += 'electron energy (eV), overlap |<vf|psi>|^2 (arb.units)'
        np.savetxt(fname, np.column_stack((energies, mcs)), header=header)


   # mcs = np.array(mcs)
   # plt.plot(energies, mcs)
   # plt.show()


def interact_plot():

    wf_dirname = 'wf'
    cs_dir = 'data'
    overlap_dir = 'overlaps'
    use_tex = True

    sym = 'p+'
    d = 0
    xt = 0.0
    xr = 0.0
    phi = 0.0

    if use_tex:
        plt.rcParams['text.latex.preamble'] = [r'\usepackage{lmodern}', r'\usepackage{bm}']
        params = {'text.usetex' : True,
                'font.size' : 10,
                'font.family': 'serif',
                #'text.latex.unicode': True
                }
        plt.rcParams.update(params)

    fig = plt.figure()
    gs = fig.add_gridspec(14,2)
    ax = fig.add_subplot(gs[0:10,:])
    bx = fig.add_subplot(gs[11:,1])
    #ax = fig.add_subplot(111)
    plt.subplots_adjust(left=0.1, bottom=0.1, top=0.93)

    # potential plot
    ax.xaxis.set_minor_locator(AutoMinorLocator(4))
    ax.yaxis.set_minor_locator(AutoMinorLocator(4))
    ax.xaxis.set_ticks_position('both')
    ax.yaxis.set_ticks_position('both')
    ax.set_xlim([-0.8, 0.8])
    ax.set_ylim([-0.2, 10.0])
    ax.set_xlabel(r'Symmetric stretch coordinate $S_1$ (bohr)')
    ax.set_ylabel(r'Incident electron energy (eV)')

    s1, v0, vloc, gam = np.loadtxt('./data/potential_sym_stretch_B_sym.dt',
            unpack=True)


    # vib energies of V0
    def En(n):
        omg_s = 0.22
        return omg_s * (n + 0.5)

    # vib states of V0
    def vib(n):
        y = []
        for x in xs:
            y.append(libwf.wf.lho_basis_fn(n, x, x0=X0_SYM))
        y = np.array(y)
        return y 

    def vib_norm(n):
        y = vib(n)
        return y /np.amax(y) / 2.0 + En(n) - En(0)

    # search for wf files 
    print('Wf directory = {}'.format(wf_dirname))
    energies = []
    for f in os.listdir(wf_dirname):
        if fnmatch.fnmatch(f, 'wf.ei*eV.sym_all.dt'):
            # extract initial electron energy from filename
            s = f.replace('eV.sym_all.dt', '')
            e = s.replace('wf.ei', '')
            energies.append(float(e))

    # sort energies in ascending order
    energies.sort()
    ne = len(energies)
    emin = energies[0]
    emax = energies[-1]
    energies = np.array(energies)

    print('  number of Wf files = ', ne)
    print('  emin = ', emin, ' eV')
    print('  emax = ', emax, ' eV')

    # ionic scattering wave function
    def psi(energy):
        y = []

        a = np.abs(energies - energy)
        ind = a.argmin()
        print('energy = ', energy, ', closest = ', energies[ind])
        fname = 'wf.ei' + '%.4f' % energies[ind] + 'eV.sym_all.dt'
        fname = os.path.join(wf_dirname, fname)
        wf = WaveFunction()
        wf.load_coefs_from_file(fname)
        for x in xs:
            y.append(wf.eval(sym, d, x, xt, xr, phi, s0=X0_SYM))

        y = np.array(y[::-1])
        return y, ind

    # |scattering wf|^2 and shifted to electron energy
    def psi2(energy):
        y, ind = psi(energy)
        y = np.abs(y)**2
        #y = y.real
        #return y / np.amax(y) * 3 + En(0) + energies[ind]
        return y + energies[ind]

    def integrand(energy, vf):
        y, ind = psi(energy)
        v = vib(vf)
        return y * v, ind

    def integrand2(energy, vf):
        y, ind = integrand(energy, vf)
        y = np.abs(y)**2
        #y = y.real
        #return y / np.amax(y) * 3 + En(0) + energies[ind]
        return y /np.amax(y) * 3 + energies[ind]


    v0 = v0[::-1] * phys_h0 - En(0)
    vloc = vloc[::-1] * phys_h0 - En(0)
    gam = gam[::-1] * phys_h0

    nx = 800
    xs = np.linspace(s1[0], s1[-1], nx)

    mask = s1 > -0.75
    ax.plot(s1[mask], v0[mask], 'C3', label=r'$V_0$')
    ax.plot(s1, vloc, label=r'$V_\mathrm{ion}$')
    ax.fill_between(s1, vloc-0.5*gam, vloc+0.5*gam, alpha=0.5, 
            label=r'$\Gamma_\mathrm{loc}$')

    vib_en = np.loadtxt('./vion_vib_energies_sym_stretch.dt')
    vib_en = vib_en * phys_h0
    for i in range(11):
        y = np.full_like(s1, vib_en[i])
        mask = y - vloc > 0.0
        ax.plot(s1[mask], y[mask], 'C0', dashes=[1,1])

    ax.plot(xs, vib_norm(0), label=r'$\chi_0$')

    vf = 7
    plt_vf, = ax.plot(xs, vib_norm(vf), label=r'$\chi_{\nu_\mathrm{f}}$')

    energy = 3.0
    wf = psi2(energy)
    plt_psi, = ax.plot(xs, wf, 'C4', label=r'$\vert\Psi\vert^2$')

    plt_f, = ax.plot(xs, integrand2(energy,vf), 'C4', dashes=[4,2], 
            label=r'$\vert\chi_{\nu_\mathrm{f}}(x)\Psi(x)\vert^2$')

    plt_vline, = ax.plot((xs[0], xs[-1]), (wf[0], wf[-1]), 'C4', dashes=[3,1,1,1])

    leg_a = ax.legend(frameon=False, loc='upper left')


    # cs plot
    bx.xaxis.set_minor_locator(AutoMinorLocator(4))
    bx.yaxis.set_minor_locator(AutoMinorLocator(4))
    bx.xaxis.set_ticks_position('both')
    bx.yaxis.set_ticks_position('both')
    #bx.set_xlim([-0.8, 0.8])
    #bx.set_ylim([-0.1, 7.0])
    bx.set_xlabel(r'Incident electron energy (eV)')
    bx.set_ylabel(r'Cross section (arb. units)')

    def get_cs(vf):

        vf = int(vf)
        fname = 'integral_cs.vf_' + str(vf) + '.0.0.0.dt'
        fname = os.path.join(cs_dir, fname)
        ele, cs = np.loadtxt(fname, unpack=True, usecols=(0,1))
        return ele, cs / np.amax(cs)

    def get_overlap(vf):

        vf = int(vf)
        fname = 'overlap_vf' + str(vf) + '.dt'
        fname = os.path.join(overlap_dir, fname)
        ele, overlap = np.loadtxt(fname, unpack=True)
        return ele, overlap / np.amax(overlap)

    ele, cs = get_cs(vf)
    plt_cs, = bx.plot(ele, cs, label=r'$\sigma_{\nu_\mathrm{f}}$')
    ele2, overlap = get_overlap(vf)
    plt_overlap, = bx.plot(ele2, overlap, 
            label=r'$\vert\langle\chi_{\nu_\mathrm{f}}\vert\Psi\rangle\vert^2$')
    plt_line, = bx.plot((energy, energy), (0.0, 1.0), 'k', dashes=[4,2], 
            label=r'$\epsilon$')
    leg_b = bx.legend(frameon=False, loc='upper left')

    # interactive legend
    int_legend = interact_legend_multi.InteractiveLegend()
    int_legend.add_legends(leg_a)
    int_legend.add_legends(leg_b)
    int_legend.init_legends()

    # -------------------------------------------------------------------------
    # sliders
    # -------------------------------------------------------------------------
    axcolor = 'lightgoldenrodyellow'

    sbox_hstart = 0.12
    sbox_vstart = 0.2
    sbox_vsize = 0.020
    sbox_hsize = 0.30
    sbox_step = sbox_vsize + 0.015
    
    def box(n):
        return plt.axes([sbox_hstart, sbox_vstart - n * sbox_step, sbox_hsize,
            sbox_vsize], facecolor=axcolor)
    
    vf_slider = wg.Slider(box(0), r'$\nu_\mathrm{f}$', 0, 22, valinit=vf, 
            valstep=1, valfmt='%0.0f')
    e_slider = wg.Slider(box(1), r'$\epsilon$ (eV)', 0.001, 5.0, valinit=energy,
            valstep=0.001)


    def update(val):

        vf = vf_slider.val
        e = e_slider.val

        plt_vf.set_ydata(vib_norm(vf))
        wf = psi2(e)
        plt_psi.set_ydata(wf)
        plt_f.set_ydata(integrand2(e, vf))
        plt_vline.set_ydata((wf[0], wf[-1]))

        ele, cs = get_cs(vf)
        plt_cs.set_ydata(cs)

        ele2, overlap = get_overlap(vf)
        plt_overlap.set_ydata(overlap)

        plt_line.set_xdata((e, e))

        fig.canvas.draw_idle()

    vf_slider.on_changed(update)
    e_slider.on_changed(update)

    plt.show()


def plot_vib():

    s1 = np.linspace(-0.4, 0.4, 500)
    s2 = np.linspace(-0.4, 0.4, 500)
 
    def vib_fn(ns, nb, s, rho):
 
        fsv = np.vectorize(libwf.wf.lho_basis_fn)
        fbv = np.vectorize(libwf.wf.lho2d_basis_fn_radial)
        return fsv(ns, s, 1.0).real * fbv(nb, 0, rho, 1.0).real
 
    
    x, y = np.meshgrid(s2, s1)
    ss = y / X0_SYM
    rhos = x / X0_BEND
 
    #f1 = vib_fn(0, 2, ss, rhos)
    #f2 = vib_fn(1, 0, ss, rhos)

    #z = -0.68 * f1 + 0.73 * f2
    #z = 0.73 * f1 + 0.68 * f2
 
    z = vib_fn(0, 0, ss, rhos) 
 
    # figure itself
    fig = plt.figure()
    ax = fig.add_subplot(111)
 
    ax.set_xlabel('Bending coordinate')
    ax.set_ylabel('Symmetric stretch coordinate')
 
    #cm = colorcet.cm["linear_worb_100_25_c53"]
    cm = colorcet.cm["coolwarm"]
    normalize = matplotlib.colors.Normalize(vmin=-1.0, vmax=1.0)
    #im = ax.pcolormesh(s1_values_interp, s2_values_interp, z_norm, 
    #        norm=normalize, cmap=cm, rasterized=True)
 
    zmax = np.amax(np.abs(z))

    im = ax.pcolormesh(s2, -s1, z / zmax, 
            norm=normalize, cmap=cm, rasterized=True)
    cbar = fig.colorbar(im)
    #cbar.set_label('| function ' + dlabel + ' ' + sym + '|^2')
 
    plt.show()




def main():

    #plot_vib()

    #sym_stretch_1d()
    #cs_overlaps_1d()
    #interact_plot()

    #sym = 's'
    #d = 0
    #xs = 0.36
    #xt = -0.81
    #xr = 0.74
    #phi = 3.2

    #psi = WaveFunction()
    #psi.load_coefs_from_file('./wf.ei2.0000eV.sym_sp.dt')
    #psi.load_coefs_from_file('./vln2.dt')
    #psi.load_coefs_from_file('./wf.ei1.0000eV.sym_all.dt')

    #time = timeit.default_timer()
    #x = psi.eval(sym, d, xs, xt, xr, phi)
    #print('time = ', timeit.default_timer() - time)

    #plot_sym_bend(psi)

    #test_psi_sym()

    fig_dir = fdtools.create_dir_if_not_exist('figs')
    #get_sym_bend_figs('./psi_in.ei1.0000eV_all.dt', fig_dir)
    #get_sym_bend_figs('./psi_in.ei2.0000eV_all.dt', fig_dir)
    get_sym_bend_figs('../../../results/model3/full/wf/wf.ei3.5025eV.sym_all.dt', fig_dir)

    #get_sym_asym_figs('./wf.ei1.0000eV.sym_all.dt', fig_dir)
    #get_sym_asym_figs('./wf.ei2.0000eV.sym_all.dt', fig_dir)
    #get_sym_asym_figs('./wf.ei3.0000eV.sym_sp.dt', fig_dir)

if __name__ == '__main__':
    main()
