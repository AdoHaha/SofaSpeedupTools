#pragma once

// Ordered double 3x3 writes into SOFA's scalar mechanical CRS.
// Only integer offsets survive an assembly. Every destination is revalidated.
#include <sofa/core/behavior/BaseLocalForceFieldMatrix.h>
#include <sofa/component/linearsystem/matrixaccumulators/AssemblingMatrixAccumulator.h>
#include <sofa/linearalgebra/CompressedRowSparseMatrix.h>
#include <array>
#include <cstddef>
#include <type_traits>
#include <vector>

namespace checked_assembly
{
namespace ls = sofa::component::linearsystem;
constexpr auto stiffness = sofa::core::matrixaccumulator::Contribution::STIFFNESS;
using NativeWriter = ls::AssemblingMatrixAccumulator<stiffness>;
using Matrix = sofa::linearalgebra::CompressedRowSparseMatrix<double>;
using Index = sofa::SignedIndex;
using Policy = sofa::core::matrixaccumulator::no_check_policy;
static_assert(std::is_same_v<SReal, double>, "This plugin requires a double precision SOFA build");
static_assert(Matrix::Policy::StoreLowerTriangularBlock && !Matrix::Policy::OrderedInsertion);

class CheckedAccumulator final : public NativeWriter
{
public:
    using NativeWriter::add;
    struct Counts { unsigned reused{}, learned{}, fallback{}; };
    Counts counts{};

    // One writer per independent local matrix. SOFA binds global storage before this call.
    void beginAssembly(std::size_t limit)
    {
        cursor = 0;
        counts = {};
        capacity = limit;
        target = dynamic_cast<Matrix*>(m_globalMatrix);
    }

private:
    using Hint = std::array<std::size_t, 3>;
    std::vector<Hint> hints;
    std::size_t cursor{}, capacity{};
    Matrix* target{};

    static bool locate(Matrix& matrix, Index row, Index col, Hint& hint, bool& learned)
    {
        // Missing explicit rows (including first fill) go through SOFA.
        if (row < 0 || col < 0 || std::size_t(row) + 2 >= matrix.rowIndex.size()
            || std::size_t(col) + 2 >= std::size_t(matrix.nBlockCol))
            return false;

        for (Index r = 0; r < 3; ++r)
        {
            if (matrix.rowIndex[row+r] != row+r)
                return false;
            const std::size_t first = matrix.rowBegin[row+r];
            const std::size_t end = matrix.rowBegin[row+r+1];
            auto& p = hint[r];
            const auto valid = [&] {
                return first <= p && p + 2 < end && matrix.colsIndex[p] == col
                    && matrix.colsIndex[p+1] == col+1 && matrix.colsIndex[p+2] == col+2;
            };
            if (valid())
                continue;
            // Do not create a pending triplet here. A later row may still fail.
            const auto* entry = matrix.wblock(row+r, col, false);
            if (!entry)
                return false;
            p = static_cast<std::size_t>(entry - matrix.colsValue.data());
            if (!valid())
                return false;
            learned = true;
        }
        return true;
    }

    void add(const Policy& policy, Index row, Index col, const sofa::type::Mat3x3d& block) override
    {
        if (target && target == m_globalMatrix && cursor < capacity)
        {
            if (cursor == hints.size())
                hints.emplace_back();
            auto& hint = hints[cursor++];
            bool learned = false;
            if (locate(*target, row + m_cachedPositionInGlobalMatrix[0],
                       col + m_cachedPositionInGlobalMatrix[1], hint, learned))
            {
                // Commit only after validating all nine positions. Keep the same
                // addition order for repeated contributions to a destination.
                for (int r = 0; r < 3; ++r)
                    for (int c = 0; c < 3; ++c)
                        target->colsValue[hint[r]+c] += block[r][c] * m_cachedFactor;
                if (learned) ++counts.learned;
                else ++counts.reused;
                return;
            }
        }
        ++counts.fallback;
        NativeWriter::add(policy, row, col, block);
    }
};
}
