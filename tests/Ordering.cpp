// Exercise solver-local permutations with scalar and XYZ-block graphs,
// disconnected paths, nonuniform widths and fresh values on a fixed graph.
#include "BandOrdering.h"
#include "BandCholesky.h"
#include <iostream>
#include <random>
#include <stdexcept>

static void check(bool valid)
{
    if (!valid) throw std::runtime_error("Band ordering test failed");
}

int main()
{
    std::mt19937 rng(9149);
    speedup::BandOrdering plan;
    speedup::BandCholesky factor;
    int changed=0, solves=0;
    for (int n=4; n<161; ++n)
    {
        std::vector<int> id(n);
        std::iota(id.begin(),id.end(),0);
        std::shuffle(id.begin(),id.end(),rng);
        std::vector<int> rows{0}, cols;
        std::vector<double> matrix(n*n);
        for (int i=0; i<n; ++i)
        {
            matrix[i*n+i]=4.;
            if (i%37!=0)
            {
                const int u=id[i],v=id[i-1];
                matrix[u*n+v]=matrix[v*n+u]=-1.;
            }
        }
        // Alternate between full symmetric and lower-only input. The original
        // lower triangle defines the equations regardless of the permutation.
        for (int i=0; i<n; ++i)
        {
            for (int j=0; j<(n%2?n:i+1); ++j)
                if (matrix[i*n+j]!=0.) cols.push_back(j);
            rows.push_back(int(cols.size()));
        }
        const int natural=factor.halfWidth(n,rows.data(),cols.data());
        check(plan.update(n,rows.data(),cols.data(),natural));
        check(!plan.update(n,rows.data(),cols.data(),natural));
        const int* p=plan.permutation();
        check(plan.width()<=natural && (p!=nullptr)==(plan.width()<natural));
        if (!p) continue;
        ++changed;
        std::vector<bool> used(n);
        for (int i=0; i<n; ++i)
        {
            check(p[i]>=0 && p[i]<n && !used[p[i]]);
            used[p[i]]=true;
            if (n%3==0) check(p[i]==p[i-i%3]+i%3);
        }
        for (double scale : {1., 0., -.75})
        {
            std::vector<double> values, rhs(n);
            for (int i=0; i<n; ++i)
            {
                for (int j=0; j<n; ++j)
                    rhs[p[i]]+=matrix[i*n+j]*(i==j?1.:scale)*(j+1.);
                for (int k=rows[i]; k<rows[i+1]; ++k)
                    values.push_back(matrix[i*n+cols[k]]*(i==cols[k]?1.:scale));
            }
            check(factor.factor(n,plan.width(),rows.data(),cols.data(),values.data(),p));
            factor.solve(rhs.data(),rhs.data());
            for (int i=0; i<n; ++i) check(std::abs(rhs[p[i]]-(i+1.))<1e-10);
            ++solves;
        }
    }
    check(changed>100);
    std::cout << solves << " permuted solves passed\n";
}
