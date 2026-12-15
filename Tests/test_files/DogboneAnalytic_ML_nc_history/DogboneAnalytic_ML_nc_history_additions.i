remora.plotfile_type = netcdf
# Eight layers and one field keep the stored copy of the refined level small
remora.n_cell        = 42 15 8
amr.blocking_factor_z = 8
remora.plot_vars_3d  = x_velocity
remora.check_int     = -1
# A name outside .gitignore's plt*, for the gold copy
remora.plot_file     = dogbone_ml
