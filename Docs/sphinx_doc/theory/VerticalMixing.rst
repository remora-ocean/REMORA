
 .. role:: cpp(code)
    :language: c++

.. _sec:VerticalMixing:

Vertical Mixing Parametrizations
================================

These equations are as given in the `ROMS documentation`_

.. _`ROMS documentation`: https://www.myroms.org/wiki/Vertical_Mixing_Parameterizations

The type of vertical mixing parametrization can be chosen in the :ref:`inputs file<list-of-parameters-15>` with the ``remora.vertical_mixing_type`` option.

Analytic Mixing
---------------

By default, the vertical mixing coefficients :math:`K_v` and :math:`K_t` (``vec_Akv`` and ``vec_Akt`` in the code)
are defined as a custom function in ``init_analytic_vmix`` in the problem's ``prob.cpp`` file. This function can be defined to be a function of simulation variables, most commonly depth :math:`z_w`. It is re-evaluated at every time step.

Generic Length Scale (GLS)
--------------------------

The Generic Length Scale (GLS) model is a two-equation turbulence closure scheme which can be tuned to behave like many of the traditional schemes such as Mellor and Yamada 2.5. This class of schemes add additional prognostic equations for the turbulent kinetic energy :math:`k=\frac{q^2}{2}` and the product :math:`kl`, where :math:`l` is a length scale. The evolution equation for TKE is:

.. math::
    \frac{D}{Dt}\left(\frac{q^2}{2}\right)-\frac{\partial}{\partial z} \left[K_q \frac{\partial}{\partial z} \left(\frac{q^2}{2}\right)\right] = P_s + P_b + \epsilon

where :math:`P_s` is the shear production, :math:`P_b` is the buoyant production, and :math:`\epsilon` is the dissipation. In model coordinates, this evolution equation becomes:

.. math::
    \frac{\partial}{\partial t} \left(\frac{H_z q^2}{mn}\right) &+ \frac{\partial}{\partial \xi} \left(\frac{H_z u q^2}{n}\right) + \frac{\partial}{\partial \eta}\left(\frac{H_z v q^2}{m}\right) + \frac{\partial}{\partial s}\left(\frac{H_z \Omega q^2}{mn}\right) - \frac{\partial}{\partial s}\left(\frac{K_q}{mnH_z}\frac{\partial q^2}{\partial s}\right)\\
    &= \frac{2 H_z}{mn}\left(P_s + P_b + \epsilon\right).

The terms on the right-hand side are:

.. math::
    P_s &= K_v \left[\left(\frac{\partial u}{\partial z}\right)^2 + \left(\frac{\partial v}{\partial z}\right)^2\right]\\
    P_b &= -K_t N^2\\
    \epsilon &= \left(c_mu^0\right)^{3+p/n} k^{3/2+m/n} \psi^{-1/n}.


The parameter :math:`\psi` is used to extablished the turbulence length scale. Its evolution equation is:

.. math::
    \frac{D\psi}{Dt} = \frac{\partial}{\partial z} \left(K_{\psi} \frac{\partial\psi}{\partial z}\right) + \frac{\psi}{k} \left(c_1 P_s + c_3 P_b - c_2 \epsilon F_{\mathrm{wall}}\right).

The coefficients :math:`c_1` and :math:`c_2` are chosen to be consistent with observations of decaying homogeneous, isotropic turbulence. The other parameter :math:`c_3` has different values of stable (:math:`c_3^+`) and unstable (:math:`c_3^-`) stratification. Also,

.. math::
    \psi &= \left(c_{\mu}^0\right)^p k^m l^n\\
    l &= \left(c_{\mu}^0\right)^3 k^{3/2}\epsilon - 1

The indices :math:`p`, :math:`m`, and :math:`n` as well as coefficients are set in the :ref:`inputs file<list-of-parameters-gls>`. The default values correspond to the :math:`k-\epsilon` turbulence model.

The equations for :math:`q` and :math:`\psi` are evolved much like the model tracer equations, including an implicit solve for vertical operations. We use a predictor-corrector scheme in which the predictor step only computes advection. The mixing coefficients are calculated from :math:`q` and :math:`l`:

.. math::
    K_v &= q l S_m + K_{v,\mathrm{background}}\\
    K_t &= q l S_h + K_{t,\mathrm{background}}\\
    K_k &= q l S_m / \sigma_k + K_{k,\mathrm{background}}\\
    K_{\psi} &= q l S_m / \sigma_{\psi} + K_{\psi,\mathrm{background}}

The constants :math:`\sigma_k = K_v / K_k` and :math:`\sigma_{\psi} = K_v / K_{\psi}` are also set in the inputs file. The stability coefficients, :math:`S_m` and :math:`S_h` are calculated using either the Galperin, Canuto-A or Canuto-B schemes.

K-Profile Parameterization (KPP)
--------------------------------

.. warning::

   KPP is experimental. REMORA has the interior mixing of the scheme only, without the surface
   and bottom boundary layers.

``remora.vertical_mixing_type = kpp`` selects the interior mixing of the K-profile
parameterization of Large, McWilliams and Doney (1994), as ROMS computes it in ``lmd_vmix.F``.
At each interior w-level, :math:`K_v` and :math:`K_t` (temperature and salinity) are the sum of
the contributions below. Each one except internal wave breaking can be turned off in the
:ref:`inputs file<list-of-parameters-kpp>`. :math:`N^2` is the squared buoyancy frequency. The
constants are fixed, with the values of ROMS ``mod_scalars.F``. At the bottom and the surface,
:math:`K_v` and :math:`K_t` keep the background values ``remora.Akv_bak`` and ``remora.Akt_bak``,
which the vertical mixing does not read.

**Shear instability** depends on the gradient Richardson number
:math:`Ri = N^2 / (S^2 + 10^{-14})`, where :math:`S^2 = (\partial u/\partial z)^2 +
(\partial v/\partial z)^2`. With :math:`Ri_0 = 0.7` and :math:`\nu_0 = 10^{-3}` m\ :sup:`2`/s,

.. math::
    \nu_{sx} = \left[1 - \min\left(1, \frac{\max(Ri, 0)}{Ri_0}\right)^2\right]^3
               \frac{S^4}{S^4 + 1.6 \times 10^{-9}\,\mathrm{s}^{-4}},
    \qquad K_v, K_t \mathrel{+}= \nu_0 \nu_{sx}.

The last factor scales the mixing with the magnitude of the shear (Polzin, 1996). By default
:math:`S^2` is taken from a conservative parabolic spline reconstruction of :math:`u` and :math:`v`
in each column, with zero shear at the bottom and surface (``remora.kpp_ri_splines``). Otherwise it is a centered difference, and :math:`Ri` can be
smoothed horizontally, by averaging to cell corners and back, and vertically, by a 1-2-1
average.

**Internal wave breaking** (Gargett and Holloway, 1984) adds
:math:`10^{-6}/\sqrt{\max(N^2, 10^{-7})}` to :math:`K_v` and :math:`10^{-7}/\sqrt{\max(N^2,
10^{-7})}` to :math:`K_t`.

**Double diffusion** depends on the density ratio :math:`R_\rho = \alpha \Delta T / (\beta
\Delta S)`, where :math:`\Delta T` and :math:`\Delta S` are the differences across the w-level,
upper minus lower, and :math:`\alpha/\beta` is that of the cell below. Where salt fingers form
(:math:`R_\rho > 1`, :math:`\Delta S > 0`), with :math:`R_0 = 1.9` and :math:`\nu_f = 10^{-3}`
m\ :sup:`2`/s,

.. math::
    \nu_S = \nu_f \left[1 - \left(\frac{\min(R_\rho, R_0) - 1}{R_0 - 1}\right)^2\right]^3,
    \qquad \nu_T = 0.7\,\nu_S.

In diffusive convection (:math:`0 < R_\rho < 1`, :math:`\Delta S < 0`),

.. math::
    \nu_T = 1.5 \times 10^{-6} \times 0.909\,
            \exp\left[4.6 \exp\left(-0.54 \left(R_\rho^{-1} - 1\right)\right)\right],
    \qquad \nu_S = \begin{cases} 0.15\,R_\rho\,\nu_T & R_\rho < 0.5 \\
                                 (1.85\,R_\rho - 0.85)\,\nu_T & R_\rho \ge 0.5 \end{cases}

in m\ :sup:`2`/s. :math:`\nu_T` and :math:`\nu_S` are added to the temperature and salinity
diffusivities.

**Convection** adds, with :math:`N_c^2 = -2 \times 10^{-5}` s\ :sup:`-2` and
:math:`\nu_c = 0.01` m\ :sup:`2`/s,

.. math::
    \nu_c \left[1 - \min\left(1, 1 - \frac{\max(N^2, N_c^2)}{N_c^2}\right)^2\right]^3

to :math:`K_v` and :math:`K_t`: nothing in stable stratification, and :math:`\nu_c` where
:math:`N^2 \le N_c^2`.

REMORA differs from ROMS in two respects:

- In a periodic direction, the horizontal average of :math:`Ri` uses the columns across the
  periodic boundary, where ROMS copies :math:`Ri` from inside the domain at every domain edge.
- ROMS computes :math:`\alpha/\beta` only with the KPP boundary layers or bulk fluxes, so with
  interior mixing alone and no bulk fluxes its double diffusion has no effect. REMORA computes
  :math:`\alpha/\beta` whenever double diffusion is on.

