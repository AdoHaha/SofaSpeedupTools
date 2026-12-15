// Verify ordered accumulation before and after compression. Exercise both
// learned positions and fallback when columns or global offsets change.
#include "CheckedAccumulator.h"
#include <sofa/core/behavior/ForceField.h>
#include <algorithm>
#include <cstring>
#include <iostream>
#include <random>
#include <stdexcept>

using namespace checked_assembly;

struct Write
{
    Index row, col;
    sofa::type::Mat3x3d values;
};

static void check(bool condition, const char* message)
{
    if (!condition) throw std::runtime_error(message);
}

static void compare(const Matrix& a, const Matrix& b)
{
    check(a.rowIndex == b.rowIndex && a.rowBegin == b.rowBegin &&
          a.colsIndex == b.colsIndex && a.colsValue.size() == b.colsValue.size() &&
          a.btemp.size() == b.btemp.size(), "Different sparse structure");
    if (!a.colsValue.empty())
        check(!std::memcmp(a.colsValue.data(), b.colsValue.data(), a.colsValue.size()*sizeof(double)),
              "Different stored values");
    for (std::size_t k = 0; k < a.btemp.size(); ++k)
    {
        const auto& x = a.btemp[k];
        const auto& y = b.btemp[k];
        check(x.l == y.l && x.c == y.c && !std::memcmp(&x.value, &y.value, sizeof(double)),
              "Different pending triplets");
    }
}

int main()
{
    auto native = sofa::core::objectmodel::New<NativeWriter>();
    auto owner = sofa::core::objectmodel::New<CheckedAccumulator>();
    auto* fast = dynamic_cast<CheckedAccumulator*>(owner.get());
    check(fast != nullptr, "Writer allocation failed");
    std::mt19937 rng(19);
    unsigned rounds = 0;
    for (int n : {32, 256, 1024})
    for (bool changes : {false, true})
    {
        Matrix a, b;
        a.resize(3*n+6, 3*n+6);
        b.resize(3*n+6, 3*n+6);
        native->setGlobalMatrix(&a);
        fast->setGlobalMatrix(&b);
        for (int step = 0; step < 24; ++step)
        {
            a.clear();
            b.clear();
            const int offset = changes && step >= 9 ? 3 : 0;
            const int stride = changes && step >= 6 ? 5 : 1;
            const double factor = step == 3 ? 0. : (step%2 ? -1. : 1.) / (step+1.);
            native->setFactor(factor);
            fast->setFactor(factor);
            const sofa::type::Vec2u shift(offset, offset);
            native->setPositionInGlobalMatrix(shift);
            fast->setPositionInGlobalMatrix(shift);
            fast->beginAssembly(step == 22 ? 0 : step == 23 ? 1 : 16*n);
            std::vector<Write> writes;
            for (int cell = 0; cell < n; ++cell)
            {
                const int nodes[] = {cell, (cell+stride)%n, (cell+7)%n, (cell+13)%n};
                for (int i : nodes)
                for (int j : nodes)
                {
                    Write w{3*i, 3*j, {}};
                    for (int r = 0; r < 3; ++r)
                        for (int c = 0; c < 3; ++c)
                            w.values[r][c] = r == c && step%3 == 0 ? 0. : (double(rng())-2147483648.)*1e-11;
                    writes.push_back(w);
                }
            }
            if (changes && step >= 12)
                std::shuffle(writes.begin(), writes.end(), rng);
            for (const auto& w : writes)
            {
                native->add(w.row, w.col, w.values);
                fast->add(w.row, w.col, w.values);
            }
            compare(a,b);
            a.compress();
            b.compress();
            compare(a,b);
            const auto stats = fast->counts;
            check(stats.reused + stats.learned + stats.fallback == writes.size(), "Incomplete counters");
            if (step == 0 || step == 22)
                check(stats.fallback == writes.size(), "Expected native writes");
            if (!changes && step >= 2 && step < 22)
                check(stats.reused == writes.size(), "No reuse in stable layout");
            if (step == 23)
                check(stats.fallback == writes.size()-1, "Hint limit ignored");
            ++rounds;
        }
    }

    // Only the first two rows are complete. Reverting to native must not double-write them.
    Matrix a,b;
    for (auto* m : {&a,&b})
    {
        m->resize(6,6);
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < (i == 2 ? 2 : 3); ++j)
                m->add(i,j,1.);
        m->compress();
    }
    native->setGlobalMatrix(&a);
    fast->setGlobalMatrix(&b);
    native->setPositionInGlobalMatrix({0,0});
    fast->setPositionInGlobalMatrix({0,0});
    fast->beginAssembly(10);
    sofa::type::Mat3x3d ones;
    ones.fill(1.);
    native->add(0,0,ones);
    fast->add(0,0,ones);
    check(fast->counts.fallback == 1, "Incomplete block accepted");
    compare(a,b);
    a.compress();
    b.compress();
    compare(a,b);
    std::cout << rounds << " rounds and incomplete block matched before and after compression\n";
}
