remora.max_step = 10
remora.plot_int = 10

# A refined patch that reaches the nudging layer along the west boundary. The coefficient
# file describes level 0, so level 1 must take its coefficients from level 0.
amr.max_level      = 1
amr.ref_ratio_vect = 2 2 1
remora.refinement_indicators = box1
remora.box1.max_level = 1
remora.box1.in_box_lo_indices_crse = 0 4
remora.box1.in_box_hi_indices_crse = 3 11
