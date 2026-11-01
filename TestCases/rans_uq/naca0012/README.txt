To run the UQ module, run SU2_CFD with turb_NACA0012_uq.cfg once for each perturbed component of the Reynolds stress
eigenvalues, setting UQ_COMPONENT= 1, 2 and 3 (and UQ_PERMUTE= NO), and with UQ_PERMUTE= YES for UQ_COMPONENT= 1
and 2 to also perturb the eigenvectors. SST_OPTIONS= UQ enables the perturbations, UQ_DELTA_B sets their magnitude
and UQ_URLX the under-relaxation factor.
