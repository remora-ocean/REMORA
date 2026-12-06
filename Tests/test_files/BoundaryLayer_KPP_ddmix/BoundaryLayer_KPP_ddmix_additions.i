# A linear equation of state in which warm water is denser. The warm, salty water under cool,
# fresh water is then stable, and in the diffusive convection regime of double diffusion:
# density ratio alpha*dT/(beta*dS) = 0.55 in the initial thermocline.
remora.vertical_mixing_type = kpp
remora.eos_type = linear
remora.Tcoef = -5.0e-5
remora.Scoef = 7.6e-4
remora.plot_vars_3d = salt temp x_velocity y_velocity z_velocity Akv Akt
