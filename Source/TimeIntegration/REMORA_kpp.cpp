#include <REMORA.H>
#include <REMORA_KPP.H>

using namespace amrex;

/**
 * Vertical viscosity Akv and diffusivities Akt of the KPP scheme of Large et al. (1994) in the
 * ocean interior: shear instability, internal wave breaking, double diffusion and convection,
 * at the interior w-levels from the old-time velocity and tracers. Corresponds to
 * lmd_vmix_tile and lmd_finish_tile in lmd_vmix.F, without the surface and bottom boundary
 * layers.
 *
 * @param[in   ] lev  level to operate on
 */
void
REMORA::kpp_vmix (int lev)
{
    BL_PROFILE("REMORA::kpp_vmix()");

    const int N = Geom(lev).Domain().size()[2]-1;
    const Box& domain = Geom(lev).Domain();
    const auto dlo = lbound(domain);
    const auto dhi = ubound(domain);
    const bool periodic_x = Geom(lev).isPeriodic(0);
    const bool periodic_y = Geom(lev).isPeriodic(1);

    const bool rimix   = solverChoice.kpp_rimix;
    const bool convec  = solverChoice.kpp_convec;
    const bool ddmix   = solverChoice.kpp_ddmix;
    const bool splines = solverChoice.kpp_ri_splines;
    const bool horavg  = solverChoice.kpp_ri_horavg;
    const bool veravg  = solverChoice.kpp_ri_veravg;

    // Bounds a zero shear, so that Rig is large where the shear vanishes
    constexpr Real eps = Real(1.0e-14);

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(*cons_old[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        Array4<Real      > const& Akv = vec_Akv[lev]->array(mfi);
        Array4<Real      > const& Akt = vec_Akt[lev]->array(mfi);
        Array4<Real const> const& bvf = vec_bvf[lev]->const_array(mfi);
        Array4<Real const> const& u   = xvel_old[lev]->const_array(mfi);
        Array4<Real const> const& v   = yvel_old[lev]->const_array(mfi);
        Array4<Real const> const& Hz  = vec_Hz[lev]->const_array(mfi);
        Array4<Real const> const& z_r = vec_z_r[lev]->const_array(mfi);
        Array4<Real const> const& t   = cons_old[lev]->const_array(mfi);
        Array4<Real const> const& alfaobeta = ddmix ? vec_alfaobeta[lev]->const_array(mfi)
                                                    : Array4<Real const>();

        const Box bx = mfi.tilebox();
        const Box bx2d = makeSlab(bx, 2, 0);
        // The interior w-levels; the coefficients at the bottom (0) and surface (N+1) are not set
        const Box wbx(IntVect(bx.smallEnd(0), bx.smallEnd(1), 1),
                      IntVect(bx.bigEnd(0), bx.bigEnd(1), N));

        // Gradient Richardson number at w-levels, over the tile and, for the horizontal
        // average, a ring of one cell around it
        const Box rig2d = horavg ? grow(bx2d, IntVect(1,1,0)) : bx2d;
        const Box rigbx(IntVect(rig2d.smallEnd(0), rig2d.smallEnd(1), 0),
                        IntVect(rig2d.bigEnd(0), rig2d.bigEnd(1), N+1));
        FArrayBox fab_Rig(rimix ? rigbx : Box(), 1, The_Async_Arena());
        auto Rig = fab_Rig.array();

        if (rimix) {
            if (splines) {
                // Shear from a conservative parabolic spline reconstruction of u and v in each
                // column, with zero shear at the bottom and surface
                FArrayBox fab_spl(rigbx, 3, The_Async_Arena());
                auto FC = fab_spl.array(0);
                auto dU = fab_spl.array(1);
                auto dV = fab_spl.array(2);
                ParallelFor(rig2d, [=] AMREX_GPU_DEVICE (int i, int j, int)
                {
                    FC(i,j,0) = Real(0.0);
                    dU(i,j,0) = Real(0.0);
                    dV(i,j,0) = Real(0.0);
                    for (int k = 1; k <= N; ++k) {
                        const Real cff = Real(1.0) / (Real(2.0) * Hz(i,j,k)
                                                      + Hz(i,j,k-1) * (Real(2.0) - FC(i,j,k-1)));
                        FC(i,j,k) = cff * Hz(i,j,k);
                        dU(i,j,k) = cff * (Real(3.0) * (u(i  ,j,k) - u(i  ,j,k-1)
                                                      + u(i+1,j,k) - u(i+1,j,k-1))
                                           - Hz(i,j,k-1) * dU(i,j,k-1));
                        dV(i,j,k) = cff * (Real(3.0) * (v(i,j  ,k) - v(i,j  ,k-1)
                                                      + v(i,j+1,k) - v(i,j+1,k-1))
                                           - Hz(i,j,k-1) * dV(i,j,k-1));
                    }
                    dU(i,j,N+1) = Real(0.0);
                    dV(i,j,N+1) = Real(0.0);
                    for (int k = N; k >= 1; --k) {
                        dU(i,j,k) -= FC(i,j,k) * dU(i,j,k+1);
                        dV(i,j,k) -= FC(i,j,k) * dV(i,j,k+1);
                        const Real shear2 = dU(i,j,k) * dU(i,j,k) + dV(i,j,k) * dV(i,j,k);
                        Rig(i,j,k) = bvf(i,j,k) / (shear2 + eps);
                    }
                });
            } else {
                const Box rigw(IntVect(rig2d.smallEnd(0), rig2d.smallEnd(1), 1),
                               IntVect(rig2d.bigEnd(0), rig2d.bigEnd(1), N));
                ParallelFor(rigw, [=] AMREX_GPU_DEVICE (int i, int j, int k)
                {
                    const Real cff = Real(0.5) / (z_r(i,j,k) - z_r(i,j,k-1));
                    const Real du = cff * (u(i  ,j,k) - u(i  ,j,k-1) + u(i+1,j,k) - u(i+1,j,k-1));
                    const Real dv = cff * (v(i,j  ,k) - v(i,j  ,k-1) + v(i,j+1,k) - v(i,j+1,k-1));
                    Rig(i,j,k) = bvf(i,j,k) / (du * du + dv * dv + eps);
                });

                if (horavg) {
                    // Outside a non-periodic domain edge, Rig is copied from the nearest
                    // column inside, as ROMS does
                    ParallelFor(rigw, [=] AMREX_GPU_DEVICE (int i, int j, int k)
                    {
                        const int ii = periodic_x ? i : amrex::Clamp(i, dlo.x, dhi.x);
                        const int jj = periodic_y ? j : amrex::Clamp(j, dlo.y, dhi.y);
                        if (ii != i || jj != j) {
                            Rig(i,j,k) = Rig(ii,jj,k);
                        }
                    });

                    // Average to cell corners, then back to cell centres
                    const Box cornerbx(IntVect(bx.smallEnd(0)-1, bx.smallEnd(1)-1, 1),
                                       IntVect(bx.bigEnd(0), bx.bigEnd(1), N));
                    FArrayBox fab_Rig0(cornerbx, 1, The_Async_Arena());
                    auto Rig0 = fab_Rig0.array();
                    ParallelFor(cornerbx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
                    {
                        Rig0(i,j,k) = Real(0.25) * (Rig(i,j  ,k) + Rig(i+1,j  ,k)
                                                  + Rig(i,j+1,k) + Rig(i+1,j+1,k));
                    });
                    ParallelFor(wbx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
                    {
                        Rig(i,j,k) = Real(0.25) * (Rig0(i,j  ,k) + Rig0(i-1,j  ,k)
                                                 + Rig0(i,j-1,k) + Rig0(i-1,j-1,k));
                    });
                }

                if (veravg) {
                    // A 1-2-1 average from the top down, in place as in ROMS, so each level
                    // reads the already averaged level above it
                    ParallelFor(bx2d, [=] AMREX_GPU_DEVICE (int i, int j, int)
                    {
                        for (int k = N-1; k >= 2; --k) {
                            Rig(i,j,k) = Real(0.25) * Rig(i,j,k-1) + Real(0.5) * Rig(i,j,k)
                                       + Real(0.25) * Rig(i,j,k+1);
                        }
                    });
                }
            }
        }

        ParallelFor(wbx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            using namespace kpp;

            // Shear instability, scaled by the shear magnitude as in Polzin (1996)
            Real nu_sx = Real(0.0);
            if (rimix) {
                const Real r = amrex::min(Real(1.0), amrex::max(Real(0.0), Rig(i,j,k)) / lmd_Ri0);
                const Real f = Real(1.0) - r * r;
                const Real shear2 = bvf(i,j,k) / (Rig(i,j,k) + eps);
                nu_sx = shear2 * shear2 / (shear2 * shear2 + Real(16.0e-10)) * f * f * f;
            }

            // Internal wave breaking (Gargett and Holloway, 1984)
            const Real cff = Real(1.0) / std::sqrt(amrex::max(bvf(i,j,k), Real(1.0e-7)));
            const Real iwm = Real(1.0e-6) * cff;
            const Real iws = Real(1.0e-7) * cff;

            Real akv  = iwm + lmd_nu0m * nu_sx;
            Real akt  = iws + lmd_nu0s * nu_sx;
            Real aks  = akt;

            if (ddmix) {
                // As in ROMS, the ratio at the cell below the w-level
                const Real ddDT = t(i,j,k,Temp_comp) - t(i,j,k-1,Temp_comp);
                Real ddDS = t(i,j,k,Salt_comp) - t(i,j,k-1,Salt_comp);
                ddDS = std::copysign(amrex::max(std::abs(ddDS), Real(1.0e-14)), ddDS);
                const Real Rrho = alfaobeta(i,j,k-1) * ddDT / ddDS;
                const KPPDoubleDiffusion dd = kpp_double_diffusion(Rrho, ddDS);
                akt += dd.nu_ddt;
                aks += dd.nu_dds;
            }

            if (convec) {
                const Real b = amrex::max(bvf(i,j,k), Real(lmd_bvfcon));
                const Real r = amrex::min(Real(1.0), (lmd_bvfcon - b) / lmd_bvfcon);
                const Real f = Real(1.0) - r * r;
                const Real nu_sxc = f * f * f;
                akv += lmd_nu0c * nu_sxc;
                akt += lmd_nu0c * nu_sxc;
                aks += lmd_nu0c * nu_sxc;
            }

            Akv(i,j,k) = akv;
            Akt(i,j,k,Temp_comp) = akt;
            Akt(i,j,k,Salt_comp) = aks;
        });
    }

    // Copies into the ghost cells outside non-periodic domain edges, as ROMS does
    Real time = zero;
    FillPatch(lev, time, *vec_Akv[lev], GetVecOfPtrs(vec_Akv), zvel_bc(), BdyVars::null,0,true,false);
    for (int n = 0; n < NAT; n++) {
        FillPatch(lev, time, *vec_Akt[lev], GetVecOfPtrs(vec_Akt), zvel_bc(), BdyVars::null,n,false,false);
    }
}
