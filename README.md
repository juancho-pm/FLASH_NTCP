# FLASH_NTCP

Code and data for "Effect of the dose distribution and organ architecture on the toxicity in FLASH radiotherapy: a modeling study"

Updated on 10/12/2026


CODE – MATLAB FUNCTIONS

NTCP_conv_flash_same_dose_R_modulation.m

INFO: implementation of the methodology to compute FLASH NTCPs as presented in the manuscript. More info in the body of the function


DATA – MATLAB WORKSPACES

NTCP_FLASH.mat

INFO: data used to create figures 2 to 5 in the article

List of variables:

D_het: vector of simulated doses, heterogeneous case.

D_hom: vector of simulated doses, homogeneous case.

d_rate:  vector of simulated dose rates.

dose_R: heterogeneous dose distribution R.

dose_B: heterogeneous dose distribution B.

F_*: interpolants for the calculation of SF_FLASH as a function of dose and dose rate:

	hom/het refers to homogeneous or heterogeneous oxygenations.
	het_33 and het_90 refers to the two heterogeneous oxygenations studied in this work.
	“n”mmHg refers to the oxygenation “n” in the homogeneous oxygenation scenarios.
	ab10 refers to an alpha/beta of 10 Gy.	

FMF: flash modifying factor for the dose and dose rate values in D_hom and d_rate.

metrica_sensibilidade: results for the sensitivity analysis of the phenomenological model, m1 and m2 (see manuscript).

n: vector of volume response parameter values.

NTCP_B(R)_ROD*: Nx3 matrices containing the results of the NTCP calculations using the ROD model for dose distribution B or R, where N is the number of n values (volume parameter). The first column contains the NTCP values for conventional RT, the second column contains the NTCP values for FLASH, the third column contains the values of D_50 for each value of n:

	hom/het refers to homogeneous or heterogeneous oxygenations.
	het_33 and het_90 refers to the two heterogeneous oxygenations studied in this work.
	“n”mmHg refers to the oxygenation “n” in the homogeneous oxygenation scenarios.
	ab10 refers to an alpha/beta of 10 Gy.
	ref02 refers to the reference NTCP value for conventional delivery 0.2.
	D50_20 refers to the reference D_50=20Gy value for the calculation of the NTCP with the 	LKB model for n=1.
	_a refers to calculations employing a dose rate modulation sampled from N(0.8, 0.1) simulating a 	multiple field delivery (more info in the manuscript). Otherwise, single field delivery.

NTCP_mod2*: Nx3 matrix containing the results of the NTCP calculations using the phenomenological model, where N is the number of n values (volume parameter), for dose distributions R (_R_) and B (_B_). The first column contains the NTCP values for conventional RT, the second column contains the NTCP values for FLASH, the third column contains the values of D_50 for each value of n. The suffix “_a” and “_a2” refer to calculations employing a dose rate modulation sampled from N(0.8, 0.1) and N(0.8, 0.1) respectively, simulating a multiple field delivery (more info in the manuscript). Otherwise, single field delivery.

NTCP_vs_a_R_hom_6mm: Nx5 matrix, where N is the number of n values (volume parameter), containing the results of the NTCP calculations for dose distribution R and oxygenation of 6 mmHg with different dose rate modulation factors. Each of the 5 columns corresponds to dose rate modulation factors sampled from N(0.8, 0.1), N(0.8, 0.2), N(0.8, 0.3), N(0.8, 0.4), and N(0.8, 0.4) with dose rate modulation factors for high-dose voxels overwritten to unity.

pp_conv*: interpolants for the calculation of SF_CONV as a function of dose:

	hom/het refers to homogeneous or heterogeneous oxygenations.
	het_33 and het_90 refers to the two heterogeneous oxygenations studied in this work.
	“n”mmHg refers to the oxygenation “n” in the homogeneous oxygenation scenarios.
	ab10 refers to an alpha/beta of 10 Gy.

SF_conv*: surviving fractions for conventional delivery for different dose values and (in the case of homogeneous oxygenation) oxygenation values:

	hom/het refers to homogeneous or heterogeneous oxygenations.
	het_33 and het_90 refers to the two heterogeneous oxygenations studied in this work.
	ab10 refers to an alpha/beta of 10 Gy.

SF_flash*: surviving fractions for FLASH delivery for different dose values, dose rate values, and (in the case of homogeneous oxygenation) oxygenation values:

	hom/het refers to homogeneous or heterogeneous oxygenations.
	het_33 and het_90 refers to the two heterogeneous oxygenations studied in this work.
	ab10 refers to an alpha/beta of 10 Gy.

random_split_*: dose rate modulation factors for dose distributions B and R sampled from N(0.8, 0.1) and N(0.8,0.2) (_2).

u_hom:  vector of simulated oxygenations, homogeneous case.



beam_structure.mat

INFO: data used to create figure 2 in the article

List of variables:

dynamics_SF_1, 2, 3, 4: dynamics of the surviving fraction for pulsed beams with dose per pulse of 0.1, 1, 4 and 10 Gy (dt=0.2e-7 s).

dynamics_u_1, 2, 3, 4: dynamics of the oxygenation for pulsed beams with dose per pulse of 0.1, 1, 4 and 10 Gy (dt=0.2e-7 s).

dynamics_SF_cont: dynamics of the surviving fraction for a continuous beam (dt=1e-7 s).

dynamics_u_cont: dynamics of the oxygenation for a continuous beam (dt=1e-7 s).
