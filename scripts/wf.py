import sys
sys.path.append('../pylib')

import numpy as np
import scipy.special
import matplotlib.pyplot as plt
import libwf
import pylab

class WaveFunction:

    def __init__(self, ns, nt, nb):

        self.ns = ns
        self.nt = nt
        self.nb = nb
        self.coefs = np.zeros((ns, nt, nb, 5, 3), dtype=complex, order='F')
        self.coefs_pp = np.zeros((ns, nt, nb, 5, 3), dtype=complex, order='F')
        self.coefs_s = np.zeros((ns, nt, nb, 5, 3), dtype=complex, order='F')
        self.coefs_pm = np.zeros((ns, nt, nb, 5, 3), dtype=complex, order='F')
        self.coefs_pz = np.zeros((ns, nt, nb, 5, 3), dtype=complex, order='F')

    def load_coefs_from_file(self, filename):

        ele_in, self.coefs = libwf.wf.load_wf_from_file(filename, 
                self.ns, self.nt, self.nb)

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


def plot(psi):

    d = 0
    xt = 0.0
    phi = 0.0
    sym = 's'
    def f(s, rho):
        
        p = ['sym', 'd', 's0', 't0', 'r0']
        f = np.vectorize(psi.eval, excluded=p)
        r = f(sym, d, s, xt, rho, phi).real
        return r


    def g(x, y):
        return (1-(x**2+y**3))*np.exp(-(x**2+y**2)/2)

    ss = np.linspace(-3.0, 3.0, 50)
    rhos = np.linspace(-3.0, 3.0, 50)

    y = f(0.0, rhos)

    plt.plot(ss, y)
    plt.show()


    x, y = np.meshgrid(ss, rhos)
    z = f(x, y)

    print('ok')

    plt.imshow(z)

    plt.show()





def main():

    ns = 30
    nt = 20
    nb = 60

    sym = 's'
    d = 0
    xs = 0.36
    xt = -0.81
    xr = 0.74
    phi = 3.2

    psi = WaveFunction(ns, nt, nb)
    psi.load_coefs_from_file('./wf.ei1.0000eV.sym_all.dt')

    print(psi.eval(sym, d, xs, xt, xr, phi))

    plot(psi)

if __name__ == '__main__':
    main()
