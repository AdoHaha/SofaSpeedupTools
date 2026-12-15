// Exercise the solver with independent CSR allocations and a real Eigen proxy.
// This unit test bypasses scene registration, which the integration suite covers.
#include "StablePatternSolver.h"
#include <stdexcept>

class Probe : public speedup::StablePatternSolver
{
public:
    Probe()
    {
        using Backend = Eigen::SimplicialLDLT<EigenSparseMatrix>;
        m_solver = std::make_unique<sofa::component::linearsolver::direct::EigenSolverWrapper<Backend>>();
        checkResidual.setValue(true);
    }
};

int main()
{
    Probe solver;
    unsigned steps = 0;
    auto run = [&](int n, int edge, double value, unsigned expected, bool indefinite=false)
    {
        Probe::Matrix a;
        a.resize(n, n);
        for (int i=0; i<n; ++i) a.add(i,i,indefinite && i==2 ? -4. : 4.);
        // All graphs have the same off-diagonal count and row offsets.
        for (int i=0; i<4; ++i) a.add(i,i^edge,1.);
        a.compress();
        for (int i=0; i<4; ++i) *a.wblock(i,i^edge,false) = value;
        Probe::Vector b(n), x(n);
        for (int i=0; i<n; ++i) b[i] = i+1.;
        solver.invert(a);
        solver.solve(a,x,b);
        if (!(solver.residual.getValue() >= 0. && solver.residual.getValue() < 1e-12))
            throw std::runtime_error("Incorrect first solve");
        for (int i=0; i<n; ++i) b[i] = 2.-i;
        solver.solve(a,x,b);
        if (solver.analyses.getValue()!=expected || solver.factors.getValue()!=++steps ||
            !(solver.residual.getValue() >= 0. && solver.residual.getValue() < 1e-12))
            throw std::runtime_error("Wrong symbolic reuse, factorization count or residual");
    };
    run(4,1,1.,1);
    run(4,1,0.,1);
    run(4,1,-1.,1);
    run(4,2,-1.,2);
    run(4,1,1.,3);
    run(5,1,1.,4);
    // Alternate between independent factor stores. Width two must fall back,
    // as must a nonpositive pivot partway through a narrow panel.
    solver.bandLimit.setValue(1);
    run(5,1,.25,4);
    run(5,2,.75,5);
    run(5,1,1.5,5);
    run(5,1,.5,6,true);
    run(5,1,-1.,6);
    if (solver.bandFactors.getValue()!=3 || solver.bandFallbacks.getValue()!=2)
        throw std::runtime_error("Band fallback counts");
    solver.bandLimit.setValue(0);
    run(5,1,.25,6);
    // Same size and row offsets, different column IDs. A new search may
    // switch back to identity. A failed permuted pivot must solve in the
    // original coordinates via Eigen, then recover on the next inversion.
    solver.bandLimit.setValue(1);
    solver.reorderBand.setValue(true);
    run(5,2,.75,6);
    run(5,2,0.,6);
    run(5,2,.5,7,true);
    run(5,2,-1.,7);
    run(5,1,.75,7);
    run(4,2,.5,7);
    if (solver.orderingBuilds.getValue()!=3 || solver.reorderedFactors.getValue()!=4 ||
        solver.bandFallbacks.getValue()!=3 || solver.selectedWidth.getValue()!=1)
        throw std::runtime_error("Permutation key, pivot fallback or natural order selection");
}
