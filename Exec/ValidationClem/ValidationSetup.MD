1D - Detoantion wave propagation

In this file, the validation strategy is detailed.
Delta_i : induction length


Mixtures        = 2H_2 + O_2 + 3.76 Ar
Initial state   = 20KPa, 295 K
Delta_i         = 240 \mu m

For 1D simulation we wiil use a shock-attached frame of reference, i.e., the left boudnary domain is inlet and rigth boundary a outlet(zero gradient). The domain legth is 417 \Delta_i(0.1 m) and run until 450 \mu sto reach steady state.  

Convergence 16 and 32 cells per \Delta_i. Since is a 1D simulation upper and bottom wall can be assumen free-slip and a litte wiwdth in that dimension. This is just to validate the solution. Initialize the profile using the ZND solution. 


2D - 