# dynamCO2

Vibrational excitation of CO2 by low-energy electron impact: Fortran code for
the nuclear dynamics in a nonlocal model of vibronically coupled anion states,
including all four vibrational modes. The model and results are described in

- [Phys. Rev. Lett. 129, 013401 (2022)](https://doi.org/10.1103/PhysRevLett.129.013401)
- [Phys. Rev. A 105, 062821 (2022)](https://doi.org/10.1103/PhysRevA.105.062821)
- [Phys. Rev. A 106, 062807 (2022)](https://doi.org/10.1103/PhysRevA.106.062807)

`models/model3` holds the parameters published in Phys. Rev. A 105, 062821; the
other models are alternative fits. This is research code, published as is.

## Build

Requires gfortran, LAPACK and [Meson](https://mesonbuild.com):

    meson setup release_build --buildtype=release
    meson compile -C release_build

## Run

    cd examples
    mkdir tmatrix
    ulimit -s unlimited
    OMP_NUM_THREADS=4 ../release_build/dynamCO2_exe config.dt

T-matrices are written to `tmatrix`. The example uses a small basis and low
energies to run quickly. Higher energies need a larger basis (see
Table I of Phys. Rev. A 105, 062821), usually preconditioning, and much more time.

Unit tests are built if [Zofu](https://github.com/acroucher/zofu) is installed;
some of them are slow or need data that are not included. The Python scripts in
`scripts` were used for postprocessing and contain paths specific to the
original runs.

The Python codes for fitting the model parameters and for most of the
postprocessing are not included.

## License

[MIT](LICENSE)
