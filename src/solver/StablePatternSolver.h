#pragma once
#include "BandCholesky.h"
#include "BandOrdering.h"
// Adapted from SOFA 25.12 EigenDirectSparseSolver.inl (SOFA contributors,
// LGPL-2.1-or-later). Keep SOFA's ordering proxy, but retain explicit zeros.
#include <sofa/component/linearsolver/direct/EigenSimplicialLDLT.h>
// Use the SDK instantiation so ordering registration lives in the same library.
#include <sofa/helper/ScopedAdvancedTimer.h>
#include <sofa/core/ObjectFactory.h>
#include <algorithm>
#include <cmath>

namespace speedup {
using LDLT = sofa::component::linearsolver::direct::EigenSimplicialLDLT<double>;

class StablePatternSolver : public LDLT
{
public:
    SOFA_CLASS(StablePatternSolver, LDLT);
    sofa::Data<unsigned> analyses, factors;
    sofa::Data<unsigned> bandLimit, bandwidth, bandFactors, bandFallbacks;
    sofa::Data<bool> reorderBand;
    sofa::Data<unsigned> selectedWidth, orderingBuilds, reorderedFactors;
    sofa::Data<bool> checkResidual;
    sofa::Data<double> residual;

    StablePatternSolver()
        : analyses(initData(&analyses, 0u, "symbolicAnalyses", "Structural analyses performed"))
        , factors(initData(&factors, 0u, "factorizations", "Successful numeric factorizations"))
        , bandLimit(initData(&bandLimit, 0u, "maxHalfBandwidth", "Opt in to band Cholesky up to this width, 0 disables"))
        , bandwidth(initData(&bandwidth, 0u, "halfBandwidth", "Largest stored distance to diagonal on the last enabled trial"))
        , bandFactors(initData(&bandFactors, 0u, "bandFactorizations", "Successful band Cholesky factorizations"))
        , bandFallbacks(initData(&bandFallbacks, 0u, "bandFallbacks", "Enabled trials falling back to Eigen LDLT"))
        , reorderBand(initData(&reorderBand, false, "reorderBand", "Try solver-local graph reordering for band Cholesky"))
        , selectedWidth(initData(&selectedWidth, 0u, "selectedHalfBandwidth", "Width after comparing with natural order"))
        , orderingBuilds(initData(&orderingBuilds, 0u, "orderingBuilds", "Band ordering searches on new stored graphs"))
        , reorderedFactors(initData(&reorderedFactors, 0u, "reorderedFactorizations", "Successful permuted band factorizations"))
        , checkResidual(initData(&checkResidual, false, "checkResidual", "Measure relative residual after solve"))
        , residual(initData(&residual, -1., "lastResidual", "Relative L2 residual or -1 if disabled"))
    {}

    void reinit() override
    {
        ready = false;
        LDLT::reinit();
    }

    void invert(Matrix& a) override
    {
        ready = false;
        a.compress();
        if (!m_solver)
        {
            msg_error() << "Missing SOFA ordering backend";
            return;
        }
        if (!valid(a))
        {
            msg_error() << "Expected a square, sorted double CRS with a nonempty row for each DOF";
            return;
        }
        // Never reuse numeric factors. Leave Eigen's pattern key untouched while
        // using the independent band storage, even if the graph changes.
        useBand = false;
        permuted = false;
        if (const unsigned limit = bandLimit.getValue())
        {
            int width = BandCholesky::halfWidth(a.rows(), a.rowBegin.data(), a.colsIndex.data());
            bandwidth.setValue(unsigned(width));
            if (reorderBand.getValue())
            {
                SCOPED_TIMER_VARNAME(orderTimer, "bandOrdering");
                if (ordering.update(a.rows(),a.rowBegin.data(),a.colsIndex.data(),width))
                    orderingBuilds.setValue(orderingBuilds.getValue()+1);
                width = ordering.width();
                permuted = ordering.permutation()!=nullptr;
            }
            selectedWidth.setValue(unsigned(width));
            if (unsigned(width) <= limit && BandCholesky::fits(a.rows(), width))
            {
                SCOPED_TIMER_VARNAME(numericBand, "factorization");
                useBand = band.factor(a.rows(), width, a.rowBegin.data(), a.colsIndex.data(), a.colsValue.data(),
                                      permuted ? ordering.permutation() : nullptr);
            }
            if (useBand)
            {
                ready = true;
                if (permuted) reorderedFactors.setValue(reorderedFactors.getValue()+1);
                bandFactors.setValue(bandFactors.getValue()+1);
                factors.setValue(factors.getValue()+1);
                return;
            }
            bandFallbacks.setValue(bandFallbacks.getValue()+1);
        }
        // The proxy consumes the view synchronously. Never cache a pointer into SOFA storage.
        EigenSparseMatrixMap view(a.rows(), a.cols(), a.colsValue.size(),
                                 a.rowBegin.data(), a.colsIndex.data(), a.colsValue.data());
        // Full square CRS implies rowBegin.size() also encodes both dimensions.
        // SOFA clears these same keys on a change of ordering backend.
        if (MfilteredrowBegin != a.rowBegin || MfilteredcolsIndex != a.colsIndex)
        {
            SCOPED_TIMER_VARNAME(symbolic, "patternAnalysis");
            m_solver->analyzePattern(view);
            MfilteredrowBegin = a.rowBegin;
            MfilteredcolsIndex = a.colsIndex;
            analyses.setValue(analyses.getValue() + 1);
        }
        {
            SCOPED_TIMER_VARNAME(numeric, "factorization");
            m_solver->factorize(view);
        }
        ready = getSolverInfo() == Eigen::Success;
        if (ready)
            factors.setValue(factors.getValue() + 1);
        else
            msg_error() << "LDLT factorization failed, Eigen status " << int(getSolverInfo());
    }

    void solve(Matrix& a, Vector& x, Vector& b) override
    {
        if (!ready || x.size() != a.rows() || b.size() != a.rows())
        {
            msg_error() << "No valid factorization for this solve";
            return;
        }
        const bool audit = checkResidual.getValue();
        Eigen::VectorXd rhs;
        if (audit) rhs = EigenVectorXdMap(b.ptr(), b.size());
        if (useBand && permuted)
        {
            // P A P^T y = P b. Restore x = P^T y before returning to SOFA.
            const auto* p = ordering.permutation();
            work.resize(a.rows());
            for (int i=0; i<a.rows(); ++i) work[p[i]]=b[i];
            band.solve(work.data(),work.data());
            for (int i=0; i<a.rows(); ++i) x[i]=work[p[i]];
        }
        else if (useBand)
            band.solve(x.ptr(), b.ptr());
        else
            LDLT::solve(a, x, b);
        if (!audit)
        {
            residual.setValue(-1.);
            return;
        }
        EigenSparseMatrixMap view(a.rows(), a.cols(), a.colsValue.size(),
                                  a.rowBegin.data(), a.colsIndex.data(), a.colsValue.data());
        const double norm = rhs.norm();
        residual.setValue((view * EigenVectorXdMap(x.ptr(), x.size()) - rhs).norm()
                          / (norm == 0 ? 1 : norm));
    }

private:
    bool ready = false;
    bool useBand = false;
    bool permuted = false;
    BandOrdering ordering;
    std::vector<double> work;
    BandCholesky band;
    static bool valid(const Matrix& a)
    {
        const auto n = a.rows();
        if (n <= 0 || a.cols() != n || a.rowIndex.size() != size_t(n) ||
            a.rowBegin.size() != size_t(n)+1 || a.rowBegin.front() != 0 ||
            a.colsIndex.size() != a.colsValue.size() ||
            size_t(a.rowBegin.back()) != a.colsIndex.size())
            return false;
        for (int i = 0; i < n; ++i)
        {
            const auto start = a.rowBegin[i], end = a.rowBegin[i+1];
            if (a.rowIndex[i] != i || end <= start || size_t(end) > a.colsIndex.size())
                return false;
            int last = -1;
            for (int j = start; j < end; ++j)
            {
                const int col = a.colsIndex[j];
                if (col <= last || col >= n) return false;
                last = col;
            }
        }
        return true;
    }
};
}

