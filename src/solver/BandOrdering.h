#pragma once
// Reduce the bandwidth of a symmetric graph without changing scene indices.
// Only the solver sees oldToNew. Every candidate competes with the input order.
#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>

namespace speedup {
class BandOrdering
{
    using List = std::vector<int>;
    using Graph = std::vector<List>;
    List rows, columns, oldToNew;
    int selected = 0;

    static int span(const List& neighbors, const List& rank, int pos)
    {
        int value = 0;
        for (int v : neighbors) value = std::max(value, std::abs(pos-rank[v]));
        return value;
    }

    // Prefer swaps which shorten the longest incident edge. For ties use
    // eighth powers so a few long edges outweigh many short ones.
    static double cost(const List& neighbors, const List& rank, int pos)
    {
        double sum = 0.;
        for (int v : neighbors)
        {
            double x = pos-rank[v];
            x *= x;
            x *= x;
            sum += x*x;
        }
        return sum;
    }

    static void refine(const Graph& graph, List& order, List& rank, List& lengths)
    {
        // Bound startup work on large or dense systems. A plain breadth-first
        // traversal is still available when local search would cost too much.
        const int n = int(order.size());
        if (n>4096) return;
        List priority(n);
        for (int pass=0; pass<50; ++pass)
        {
            for (int u : order) lengths[u] = span(graph[u],rank,rank[u]);
            priority = order;
            std::sort(priority.begin(),priority.end(),[&](int a,int b) {
                return lengths[a]!=lengths[b] ? lengths[a]>lengths[b] : a<b;
            });
            bool changed = false;
            for (int u : priority)
            {
                if (lengths[u] < .9*lengths[priority.front()]) break;
                const int x = rank[u];
                int low=n, high=0;
                for (int v : graph[u])
                {
                    low = std::min(low,rank[v]);
                    high = std::max(high,rank[v]);
                }
                const int radius = std::max(x-low,high-x);
                const int middle = (low+high)/2;
                const int step = middle>x ? 1 : -1;
                for (int z=middle; z!=x && std::abs(middle-z)<64; z-=step)
                {
                    const int v = order[z];
                    const int trial = std::max({span(graph[v],rank,x),z-low,high-z});
                    if (trial>radius) continue;
                    if (trial==radius && cost(graph[u],rank,z)+cost(graph[v],rank,x)
                                      >= cost(graph[u],rank,x)+cost(graph[v],rank,z)) continue;
                    std::swap(rank[u],rank[v]);
                    std::swap(order[x],order[z]);
                    changed = true;
                    break;
                }
            }
            if (!changed) break;
        }
    }

    // Degree-ordered breadth-first traversal. Keep the final level as a set
    // of starting vertices for the return traversal across a beam cross section.
    static List traverse(const Graph& graph, List& order, List& distance)
    {
        for (int u : order) distance[u]=0;
        for (std::size_t k=0; k<order.size(); ++k)
        {
            const int u = order[k];
            for (int v : graph[u])
                if (distance[v]<0)
                {
                    distance[v] = distance[u]+1;
                    order.push_back(v);
                }
        }
        auto first = order.end()-1;
        while (first!=order.begin() && distance[*(first-1)]==distance[order.back()]) --first;
        return List(first,order.end());
    }

    static List arrange(const Graph& graph)
    {
        const int n = int(graph.size());
        List roots(n), distance(n,-1), rank(n), result(n), lengths(n);
        std::iota(roots.begin(),roots.end(),0);
        std::stable_sort(roots.begin(),roots.end(),[&](int a,int b){return graph[a].size()<graph[b].size();});
        std::vector<double> smooth(n), temp(n);
        int start=0;
        for (int seed : roots)
        {
            if (distance[seed]>=0) continue;
            List forward{seed};
            List back = traverse(graph,forward,distance);
            if (forward.size()==1)
            {
                result[seed] = start++;
                continue;
            }
            for (int u : forward) distance[u]=-1;
            traverse(graph,back,distance);
            int best=n;
            auto consider = [&](List order, bool improve)
            {
                for (int k=0; k<int(order.size()); ++k) rank[order[k]]=k;
                auto keep = [&] {
                    int width=0;
                    for (int u : order) width=std::max(width,span(graph[u],rank,rank[u]));
                    if (width>=best) return;
                    best=width;
                    for (int u : order) result[u]=start+int(order.size())-1-rank[u];
                };
                keep();
                if (improve) { refine(graph,order,rank,lengths); keep(); }
            };
            consider(forward,false);
            consider(back,false);
            // Smooth the rank over neighbors to reduce dependence on arbitrary
            // tie breaks. Limit refinement to modest connected components.
            if (back.size()<=4096 && best>1 &&
                std::all_of(back.begin(),back.end(),[&](int v){return graph[v].size()<=128;}))
            {
                for (int k=0; k<int(back.size()); ++k) smooth[back[k]]=k;
                for (int step=1; step<=50; ++step)
                {
                    for (int u : back)
                    {
                        double sum=0.;
                        for (int v : graph[u]) sum+=smooth[v];
                        temp[u]=.5*(smooth[u]+sum/graph[u].size());
                    }
                    smooth.swap(temp);
                    if (step==16 || step==50)
                    {
                        List trial=back;
                        std::sort(trial.begin(),trial.end(),[&](int a,int b){
                            return smooth[a]!=smooth[b] ? smooth[a]<smooth[b] : a<b;
                        });
                        consider(trial,true);
                    }
                }
            }
            start+=int(back.size());
        }
        return result;
    }

public:
    // The full structural key is independent of the fallback Eigen analysis.
    bool update(int n, const int* offsets, const int* cols, int natural)
    {
        if (rows.size()==std::size_t(n)+1 && std::equal(rows.begin(),rows.end(),offsets)
            && std::equal(columns.begin(),columns.end(),cols))
            return false;
        rows.assign(offsets,offsets+n+1);
        columns.assign(cols,cols+offsets[n]);
        const int block = n%3==0 ? 3 : 1;
        Graph graph(n/block);
        for (int i=0; i<n; ++i)
            for (int k=offsets[i]; k<offsets[i+1]; ++k)
            {
                const int u=i/block, v=cols[k]/block;
                if (u==v) continue;
                graph[u].push_back(v);
                graph[v].push_back(u);
            }
        for (auto& neighbors : graph)
        {
            std::sort(neighbors.begin(),neighbors.end());
            neighbors.erase(std::unique(neighbors.begin(),neighbors.end()),neighbors.end());
        }
        for (auto& neighbors : graph)
            std::stable_sort(neighbors.begin(),neighbors.end(),[&](int a,int b){
                return graph[a].size()<graph[b].size();
            });
        List rank=arrange(graph);
        oldToNew.resize(n);
        for (int i=0; i<n; ++i) oldToNew[i]=block*rank[i/block]+i%block;
        selected=0;
        for (int i=0; i<n; ++i)
            for (int k=offsets[i]; k<offsets[i+1]; ++k)
                selected=std::max(selected,std::abs(oldToNew[i]-oldToNew[cols[k]]));
        if (selected>=natural)
        {
            selected=natural;
            oldToNew.clear();
        }
        return true;
    }

    int width() const { return selected; }
    const int* permutation() const { return oldToNew.empty() ? nullptr : oldToNew.data(); }
};
}
