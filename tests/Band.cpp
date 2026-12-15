// Independent SPD systems with known solutions, holes, explicit zeros and
// every panel remainder. No Eigen ordering or SOFA scene is required here.
#include "BandCholesky.h"
#include <random>
#include <stdexcept>
#include <iostream>

using speedup::BandCholesky;

static void check(bool ok)
{
    if (!ok) throw std::runtime_error("Band Cholesky test failed");
}

int main()
{
    BandCholesky factor;
    std::mt19937 rng(4387);
    std::uniform_real_distribution<double> random(-1,1);
    check(!factor.fits(1000000,128));
    check(!factor.fits(0,0));
    check(!factor.fits(17,-1));
    int trials = 0;
    for (int n=1; n<=130; ++n)
    for (int width : {0, 1, 2, 3, 4, 5, 6, 11, 38, 65, 95, 128, n-1})
    {
        if (width>=n) continue;
        std::vector<int> offsets{0}, cols;
        std::vector<double> values, exact(n), b(n);
        for (auto& x : exact) x = random(rng);
        // Strict diagonal dominance gives a symmetric positive definite matrix.
        std::vector<double> matrix(n*n);
        for (int i=0; i<n; ++i)
        {
            matrix[i*n+i] += 1.;
            for (int j=std::max(0,i-width); j<i; ++j)
            {
                if (rng()%5==0) continue;
                const double entry = random(rng);
                matrix[i*n+j] = matrix[j*n+i] = entry;
                matrix[i*n+i] += std::abs(entry);
                matrix[j*n+j] += std::abs(entry);
            }
        }
        for (int i=0; i<n; ++i)
        {
            for (int j=0; j<n; ++j)
            {
                const double v = matrix[i*n+j];
                b[i] += v*exact[j];
                if (v!=0. || std::abs(i-j)==width)
                {
                    cols.push_back(j);
                    values.push_back(v);
                }
            }
            offsets.push_back(int(cols.size()));
        }
        check(factor.halfWidth(n,offsets.data(),cols.data())==width);
        check(factor.factor(n,width,offsets.data(),cols.data(),values.data()));
        factor.solve(b.data(),b.data());
        for (int i=0; i<n; ++i) check(std::abs(b[i]-exact[i])<1e-12);
        ++trials;
    }
    const int offsets[] = {0,1,2};
    const int cols[] = {0,1};
    const double singular[] = {1.,0.};
    check(!factor.factor(2,0,offsets,cols,singular));
    std::cout << trials << " SPD systems passed\n";
}
