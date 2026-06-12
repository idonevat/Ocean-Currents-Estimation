[README.md](https://github.com/user-attachments/files/28904442/README.md)
This repository contains the MATLAB code associated with the manuscript.

The code is organized into two experiment folders:

1. experiment_1_reanalysis/
   This folder contains the workflow based on the publicly available ocean reanalysis data.
   The figures correspond the Figures 5-8 in the paper 
   The Reanalysis data is stored in reanalysis_makassar.mat

2. experiment_2_pseudo_AIS/
   This folder contains the synthetic simulation framework using a pseudo-dataset that allows the code to be run without access to the restricted ship-borne AIS observations.
    The figures correspond the Figures 1-4 in the paper

Each folder contains a `run_simulation.m` script that reproduces the corresponding set of simulations. To run all simulations, execute:

    run_all.m

from the repository root directory.

NOTE: Figures 9-11 are based on ship-borne AIS observations which are
      subject to third-party access restrictions and cannot be shared.
