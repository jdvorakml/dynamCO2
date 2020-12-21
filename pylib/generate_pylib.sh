#!/bin/bash
# create python lib using numpy f2py:
python3 -m numpy.f2py --overwrite-signature wf.f90 -m libwf -h libwf.pyf
python3 -m numpy.f2py -c libwf.pyf wf.f90
