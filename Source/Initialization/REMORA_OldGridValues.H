#ifndef REMORA_OLD_GRID_VALUES_H_
#define REMORA_OLD_GRID_VALUES_H_

#include <AMReX_MultiFab.H>
#include <AMReX_Geometry.H>

#include <deque>

/**
 * Puts the values a level's fields had on its old grids back on its new ones, after the new
 * ones have been filled from the coarse level, the old grids and the boundary conditions.
 *
 * Where the old grids had valid cells or faces, every copy of them on the new grids, ghost
 * cells included, takes the old value, also where the boundary conditions have written faces on
 * the domain edge.
 *
 * The old ghost cells the new grids do not cover are kept too. The next step reads some of
 * them before it fills them again, and they cannot be rebuilt from the valid cells: beyond an
 * open boundary Zt_avg1 is the average of a free surface the boundary condition evolves, and
 * beyond a coarse-fine interface it is the average of what the fast steps interpolated. Ghost
 * cells outside the domain next to newly covered cells keep the new fill instead, which goes
 * with those cells.
 */
class OldGridValues
{
public:
    explicit OldGridValues (const amrex::Geometry& geom) : m_geom(geom) {}

    /**
     * @param[inout] dst  field on the new grids, already filled
     * @param[in   ] old  the same field on the old grids
     */
    void keep (amrex::MultiFab& dst, const amrex::MultiFab& old)
    {
        const int ncomp = dst.nComp();
        AMREX_ASSERT(old.nComp() == ncomp && old.ixType() == dst.ixType());
        const amrex::IntVect ng = amrex::min(old.nGrowVect(), dst.nGrowVect());
        if (dst.boxArray() == old.boxArray() && dst.DistributionMap() == old.DistributionMap()) {
            amrex::MultiFab::Copy(dst, old, 0, 0, ncomp, ng);
            return;
        }
        const Pieces& pieces = find_pieces(dst.boxArray(), old, ng);
        if (pieces.ba.empty()) { return; }
        amrex::MultiFab src(pieces.ba, pieces.dm, ncomp, 0);
        for (amrex::MFIter mfi(src); mfi.isValid(); ++mfi) {
            const amrex::Box& bx = mfi.validbox();
            const int n = mfi.index();
            src[mfi].copy<amrex::RunOn::Device>(old[pieces.box[n]],
                                                amrex::shift(bx, -pieces.shift[n]), 0,
                                                bx, 0, ncomp);
        }
        dst.ParallelCopy(src, 0, 0, ncomp, amrex::IntVect(0), ng, m_geom.periodicity());
    }

private:
    enum class Region { valid, beyond_edge, ghost };

    /** Grow a box that reaches a non-periodic edge of the domain by the ghost cells beyond it */
    void grow_beyond_edge (amrex::Box& b, const amrex::Box& domain, const amrex::IntVect& ng) const
    {
        for (int d = 0; d < 2; ++d) {
            if (m_geom.isPeriodic(d)) { continue; }
            if (b.smallEnd(d) <= domain.smallEnd(d)) { b.growLo(d, ng[d]); }
            if (b.bigEnd(d) >= domain.bigEnd(d)) { b.growHi(d, ng[d]); }
        }
    }

    /** The cells to copy, as boxes that overlap neither each other nor each other's periodic
     *  images, so that the copy does not depend on its order. Box n holds the cells of old
     *  box box[n], moved by shift[n], on the rank that owns that old box. */
    struct Pieces {
        amrex::IndexType type;
        amrex::IntVect ng;
        bool is_2d = false;
        amrex::BoxArray ba;
        amrex::DistributionMapping dm;
        amrex::Vector<int> box;
        amrex::Vector<amrex::IntVect> shift;
    };

    /** The pieces for fields of old's index type and extent, made on first use */
    const Pieces& find_pieces (const amrex::BoxArray& new_ba, const amrex::MultiFab& old,
                               const amrex::IntVect& ng)
    {
        const bool is_2d = old.boxArray()[0].length(2) == 1;
        for (const auto& p : m_pieces) {
            if (p.type == old.ixType() && p.ng == ng && p.is_2d == is_2d) { return p; }
        }
        m_pieces.emplace_back();
        Pieces& p = m_pieces.back();
        p.type = old.ixType();
        p.ng = ng;
        p.is_2d = is_2d;

        // Boxes span the water column, so all that follows is horizontal
        const amrex::Box column = old.boxArray()[0];
        auto slabs = [] (const amrex::BoxArray& ba) {
            amrex::BoxList bl(ba.ixType());
            for (int i = 0; i < ba.size(); ++i) {
                amrex::Box b = ba[i];
                b.setRange(2, 0);
                bl.push_back(b);
            }
            return bl;
        };
        const amrex::IntVect ngh(ng[0], ng[1], 0);
        const amrex::BoxArray old_ba(slabs(old.boxArray()));
        const amrex::BoxArray new_slabs(slabs(new_ba));

        // One period in the periodic directions, and the ghost cells beyond the other edges
        amrex::Box domain = amrex::convert(m_geom.Domain(), p.type);
        domain.setRange(2, 0);
        amrex::Box canonical = domain;
        for (int d = 0; d < 2; ++d) {
            if (!m_geom.isPeriodic(d)) {
                canonical.grow(d, ng[d]);
            } else if (p.type.nodeCentered(d)) {
                canonical.growHi(d, -1);
            }
        }

        // Where the new fill stays: what only the new grids cover, carried outward across the
        // domain edges; and, for the old ghost cells, everything the new grids cover
        amrex::BoxList new_cover = new_slabs.boxList();
        for (int i = 0; i < new_slabs.size(); ++i) {
            for (amrex::Box b : old_ba.complementIn(new_slabs[i])) {
                grow_beyond_edge(b, domain, ng);
                new_cover.push_back(b);
            }
        }

        // First the valid regions of the old boxes; then the ghost cells straight across a
        // domain edge from a box's own valid cells, which another box's ghost cells may hold
        // out of date, as no exchange reaches them; then the other ghost cells. Each cell goes
        // to the first box that has it.
        const auto shifts = m_geom.periodicity().shiftIntVect(ngh);
        amrex::BoxList result(p.type);
        amrex::Vector<int> owner;
        for (const Region region : {Region::valid, Region::beyond_edge, Region::ghost}) {
            const bool ghosts = (region != Region::valid);
            amrex::BoxList candidates(p.type);
            amrex::Vector<int> candidate_box;
            amrex::Vector<amrex::IntVect> candidate_shift;
            for (int i = 0; i < old_ba.size(); ++i) {
                amrex::Box region_box = old_ba[i];
                if (region == Region::beyond_edge) {
                    grow_beyond_edge(region_box, domain, ng);
                } else if (region == Region::ghost) {
                    region_box.grow(ngh);
                }
                for (const amrex::IntVect& iv : shifts) {
                    const amrex::Box b = amrex::shift(region_box, iv) & canonical;
                    if (b.ok()) {
                        candidates.push_back(b);
                        candidate_box.push_back(i);
                        candidate_shift.push_back(iv);
                    }
                }
            }
            amrex::BoxList excluded(p.type);
            if (ghosts) {
                excluded = result;
                for (const amrex::Box& b : new_cover) {
                    for (const amrex::IntVect& iv : shifts) {
                        const amrex::Box c = amrex::shift(b, iv) & canonical;
                        if (c.ok()) { excluded.push_back(c); }
                    }
                }
            }
            const amrex::BoxArray excluded_ba(std::move(excluded));
            const amrex::BoxArray candidate_ba(std::move(candidates));
            for (int n = 0; n < candidate_ba.size(); ++n) {
                const amrex::Box& bx = candidate_ba[n];
                amrex::BoxList cut(p.type);
                for (const auto& [m, b] : candidate_ba.intersections(bx)) {
                    if (m < n) { cut.push_back(b); }
                }
                if (ghosts) {
                    for (const auto& isect : excluded_ba.intersections(bx)) {
                        cut.push_back(isect.second);
                    }
                }
                const amrex::BoxList left = cut.isEmpty()
                    ? amrex::BoxList(bx) : amrex::BoxArray(std::move(cut)).complementIn(bx);
                for (const amrex::Box& b : left) {
                    result.push_back(b);
                    p.box.push_back(candidate_box[n]);
                    p.shift.push_back(candidate_shift[n]);
                    owner.push_back(old.DistributionMap()[candidate_box[n]]);
                }
            }
        }
        for (amrex::Box& b : result) {
            b.setRange(2, column.smallEnd(2) - ng[2], column.length(2) + 2*ng[2]);
        }
        p.ba = amrex::BoxArray(std::move(result));
        p.dm = amrex::DistributionMapping(std::move(owner));
        return p;
    }

    amrex::Geometry m_geom;
    std::deque<Pieces> m_pieces;
};

#endif
