#ifndef TEST_BC_REFLECTION_H
#define TEST_BC_REFLECTION_H

#include "BC/Constant.H"
#include "BC/Expression.H"
#include <AMReX_FArrayBox.H>

namespace Test::BC
{
inline int ReflectGhostCells(::BC::BC<Set::Scalar> &bc)
{
    constexpr int nghost = 2;
    const amrex::Box domain(amrex::IntVect(1), amrex::IntVect(6));
    const amrex::RealBox bounds({ AMREX_D_DECL(0., 0., 0.) }, { AMREX_D_DECL(1., 1., 1.) });
    bc.define(amrex::Geometry(domain, bounds, amrex::CoordSys::cartesian, amrex::Array<int, AMREX_SPACEDIM>{}));
    amrex::FArrayBox fab(amrex::grow(domain, nghost), 2, amrex::The_Managed_Arena());
    const auto data = fab.array();
    amrex::LoopOnCpu(fab.box(), [=](int i, int j, int k) {
        data(i, j, k, 0) = data(i, j, k, 1) = 1000 + i + 10 * j + 100 * k;
    });

    bc.FillBoundary(fab, domain, nghost, 0, 2, 0.0);
    amrex::Gpu::streamSynchronize();

    int failed = 0;
    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir)
        for (int side : { -1, 1 })
            for (int layer = 1; layer <= nghost; ++layer)
            {
                amrex::IntVect ghost(3), interior(3);
                const int edge = side < 0 ? domain.smallEnd(dir) : domain.bigEnd(dir);
                ghost[dir] = edge + side * layer;
                interior[dir] = edge - side * (layer - 1);
                failed += data(ghost, 0) != data(interior, 0);
                failed += data(ghost, 1) != -data(interior, 1);
            }
    return failed;
}

inline int Reflection()
{
    IO::ParmParse pp("reflection_test");
    const amrex::Vector<std::string> types{ "REFLECT_EVEN", "REFLECT_ODD" };
    for (const auto *face : { AMREX_D_DECL("xlo", "ylo", "zlo"), AMREX_D_DECL("xhi", "yhi", "zhi") })
        pp.addarr(std::string("type.") + face, types);

    ::BC::Constant constant(2);
    ::BC::Expression expression(2);
    pp.queryclass(constant);
    pp.queryclass(expression);
    return ReflectGhostCells(constant) + ReflectGhostCells(expression);
}
}
#endif
