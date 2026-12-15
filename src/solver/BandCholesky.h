#pragma once
// Direct LL^T for real SPD systems in natural or permuted band order.
// Each column stores its diagonal first, then consecutive lower entries.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace speedup {
class BandCholesky
{
public:
    // The caller validates square sorted CRS before inspecting the row endpoints.
    static int halfWidth(int n, const int* offsets, const int* cols)
    {
        int width = 0;
        for (int i=0; i<n; ++i)
            width = std::max({width, i-cols[offsets[i]], cols[offsets[i+1]-1]-i});
        return width;
    }

    static bool fits(int n, int width)
    {
        constexpr std::size_t capacity = (64u << 20) / sizeof(double);
        return n>0 && width>=0 &&
               std::size_t(width)+4 <= capacity/std::size_t(n);
    }

    // Pack fresh numeric values on every inversion. Input uses the same lower
    // triangle as Eigen's SimplicialLDLT. Three extra rows pad four-column panels.
    bool factor(int n, int width, const int* offsets, const int* cols, const double* values,
                const int* permutation=nullptr)
    {
        order = 0;
        if (!fits(n, width)) return false;
        pitch = width+4;
        data.assign(std::size_t(n)*pitch, 0.);
        if (permutation) panelEnds.assign((n+3)/4,0);
        for (int i=0; i<n; ++i)
        {
            for (int j=offsets[i]; j<offsets[i+1] && cols[j]<=i; ++j)
            {
                // Preserve the original lower triangle even when the ordering
                // reverses an edge. Reflected entries need not match bitwise.
                const int r=permutation ? permutation[i] : i;
                const int c=permutation ? permutation[cols[j]] : cols[j];
                const int distance=std::abs(r-c);
                if (distance > width) return false;
                const int start=std::min(r,c);
                column(start)[distance] = values[j];
                if (permutation && values[j]!=0.)
                    panelEnds[start/4]=std::max(panelEnds[start/4],std::max(r,c)+1);
            }
        }

        int reach=0;
        for (int k=0; k<n; k+=4)
        {
            const int next = std::min(n,k+4);
            // A Schur update never reaches past the furthest row encountered
            // in the original columns up through this panel. Refresh this
            // numeric envelope each inversion, including explicit zero crossings.
            if (permutation) reach=std::max({reach,next,panelEnds[k/4]});
            const int end = permutation ? reach : std::min(n,k+pitch);
            // Factor the panel. Cholesky fill cannot extend the original band.
            for (int j=k; j<next; ++j)
            {
                double* x = column(j);
                for (int q=k; q<j; ++q)
                {
                    const double* y = column(q)+(j-q);
                    const double scale = y[0];
                    for (int i=0; i<end-j; ++i) x[i] -= scale*y[i];
                }
                if (!(x[0]>0.) || !std::isfinite(x[0])) return false;
                x[0] = std::sqrt(x[0]);
                const double inv = 1./x[0];
                for (int i=1; i<end-j; ++i) x[i] *= inv;
            }
            // Apply all four outer products in one contiguous pass over each
            // trailing column. A short last panel has no trailing columns.
            for (int j=next; j<end; ++j)
            {
                const double* a = column(k)+(j-k);
                const double* b = a+pitch-1;
                const double* c = b+pitch-1;
                const double* d = c+pitch-1;
                double* x = column(j);
                const double u=a[0], v=b[0], w=c[0], z=d[0];
                for (int i=0; i<end-j; ++i)
                    x[i] = (((x[i]-u*a[i])-v*b[i])-w*c[i])-z*d[i];
            }
        }
        order = n;
        return true;
    }

    // The original RHS may alias the destination. Reuse L for multiple solves.
    void solve(double* x, const double* b) const
    {
        if (x != b) std::copy_n(b,order,x);
        for (int j=0; j<order; ++j)
        {
            const double* l = column(j);
            const double y = x[j] /= l[0];
            const int count = std::min(order-j,pitch-3);
            for (int i=1; i<count; ++i) x[j+i] -= l[i]*y;
        }
        for (int j=order-1; j>=0; --j)
        {
            const double* l = column(j);
            double y = x[j];
            const int count = std::min(order-j,pitch-3);
            for (int i=1; i<count; ++i) y -= l[i]*x[j+i];
            x[j] = y/l[0];
        }
    }

private:
    int pitch = 0, order = 0;
    std::vector<double> data;
    std::vector<int> panelEnds;
    double* column(int j) { return data.data()+std::size_t(j)*pitch; }
    const double* column(int j) const { return data.data()+std::size_t(j)*pitch; }
};
}
