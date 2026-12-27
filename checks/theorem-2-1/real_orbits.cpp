// Exact finite tests of Perry, Theorem 2.1. Use run.py to certify cubic bounds.
#ifdef NDEBUG
#error "Use a build with assertions enabled"
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <map>
#include <set>
#include <vector>
using namespace std;
using I = long long;
using A = array<I,4>;  // Numerator in an integral power or radical basis
constexpr I M = 10000000000000LL;
I scale[4];
int order, denominator;

// The approximate square root only initializes the exact integer correction.
I radical(int n) {
    I z = sqrtl(n)*M;
    __int128 v = (__int128)n*M*M;
    while ((__int128)z*z > v) --z;
    while ((__int128)(z+1)*(z+1) <= v) ++z;
    return z;
}
int sign(A a, int bound=0) {
    I v=(a[0]-bound*denominator)*M, error=0;
    for (int i=1;i<4;++i) {
        v += a[i]*scale[i];
        error += abs(a[i]);
    }
    assert(error==0 || abs(v)>error);
    return (v>0)-(v<0);
}
A sub(A a,A b) {
    for (int i=0;i<4;++i) a[i]-=b[i];
    return a;
}
A positive(A a) {
    if (sign(a)<0) for (auto &v:a) v=-v;
    return a;
}
A act(A a,int i) {
    if (order==3) {
        // t^3+t^2-2t-1=0, t>1. A generator sends t to t^2-2.
        for (;i>0;--i) a={a[0]-2*a[1]+3*a[2],-a[2],a[1]-a[2],0};
    } else {
        if (i&1) {a[1]=-a[1]; a[3]=-a[3];}
        if (i&2) {a[2]=-a[2]; a[3]=-a[3];}
    }
    return a;
}
int relative(int i,int j) { return order==3 ? (j-i+3)%3 : (i^j); }
struct Graph {
    int edges, vertices, equal=0, meet=0;
    bool matching, paths=true;
    vector<int> incidences;
    Graph(A x,A y) {
        // In real fields equality of squares is equality of absolute values.
        A g=sub(x,y);
        array<array<A,2>,4> e;
        set<set<A>> distinct;
        map<A,int> masks;
        for (int i=0;i<order;++i) {
            e[i]={positive(act(x,i)),positive(act(y,i))};
            auto [u,v]=e[i];
            assert(u!=v);
            distinct.insert({u,v});
            masks[u]|=1<<i;
            masks[v]|=1<<i;
        }
        edges=distinct.size();
        vertices=masks.size();
        matching=2*edges==vertices;
        for (const auto &kv : masks) incidences.push_back(kv.second);
        sort(incidences.begin(),incidences.end());
        // A graph with no isolates is a union of P3s exactly when
        // every edge has just one distinct neighbor.
        for (const auto &s : distinct) {
            int neighbors=0;
            for (const auto &t : distinct)
                if (s!=t && (t.count(*s.begin()) || t.count(*s.rbegin()))) ++neighbors;
            if (neighbors!=1) paths=false;
        }
        for (int i=0;i<order;++i) for (int j=0;j<order;++j) {
            int overlap=0, marks=0;
            for (int a=0;a<2;++a) for (int b=0;b<2;++b) if (e[i][a]==e[j][b]) {
                ++overlap;
                marks=(a==b)?1:-1;
            }
            int bit=1<<(4*i+j);
            if (overlap) meet|=bit;
            if (overlap==2) equal|=bit;
            A z=act(g,relative(i,j));
            assert((overlap==0)==(sign(positive(z),2)<=0 && positive(z)!=g));
            if (overlap==1)
                assert(sign(z)*sign(act(g,relative(j,i)))==marks);
        }
    }
};
int main() {
    I total=0, exceptional=0;
    for (auto [p,q,r,T] : vector<array<int,4>>{
         {10,17,3,27},{2,3,2,19},{2,5,3,19},{3,7,4,19},{5,13,5,19},
         {0,0,2,30},{0,0,3,30}}) {
        order=p?4:3;
        denominator=r;
        // See run.py for the interval certificates of t and t^2.
        scale[1]=p?radical(p):12469796037174LL;
        scale[2]=p?radical(q):15549581320873LL;
        scale[3]=radical(p*q);
        vector<A> single;
        vector<pair<A,A>> candidates;
        int D=p?T:0;
        for (int a=-T;a<=T;++a) for (int b=-T;b<=T;++b)
        for (int c=-T;c<=T;++c) for (int d=-D;d<=D;++d) {
            A x={a,b,c,d}, y={};
            if (sign(x,3)<=0) continue;
            bool ok=true;
            // A second absolute outlier forces y. Otherwise y also has
            // only one absolute outlier, by invertibility of the action.
            for (int i=1;i<order;++i) {
                A z=positive(act(x,i));
                if (z==x || sign(z,1)<=0) continue;
                if (sign(sub(x,z))<=0 || sign(z,3)<=0 || (y!=A{} && z!=y)) {
                    ok=false; break;
                }
                y=z;
            }
            if (!ok) continue;
            if (y==A{}) single.push_back(x);
            else if (all_of(y.begin(),y.end(),[T](I v){return abs(v)<=T;}))
                candidates.emplace_back(x,y);
        }
        for (A x:single) for (A y:single)
            if (sign(sub(x,y))>0) candidates.emplace_back(x,y);
        map<A,vector<A>> by_gap;
        I eligible=0, excluded=0, usual=0, split=0, split2=0, small=0, tri=0, claw=0;
        for (auto [x,y]:candidates) {
            A g=sub(x,y);
            if (sign(sub(y,g),1)<=0) continue;
            bool ok=true;
            for (int i=0;i<order;++i) {
                A u=positive(act(x,i)), v=positive(act(y,i));
                for (A z:{u,v}) assert(sign(z,1)<=0 || z==x || z==y);
                if (sign(u,1)<=0 && sign(v,1)<=0 && positive(act(g,i))==g) ok=false;
            }
            if (!ok) {++excluded; continue;}
            ++eligible;
            by_gap[g].push_back(x);
        }
        for (auto &[g,L]:by_gap) {
            sort(L.begin(),L.end(),[](A x,A y){return sign(sub(x,y))<0;});
            assert(adjacent_find(L.begin(),L.end())==L.end());
            vector<Graph> graphs;
            graphs.reserve(L.size());
            for (A x:L) {
                Graph F(x,sub(x,g));
                tri+=F.edges==3 && F.vertices==3;
                claw+=F.edges==3 && F.vertices==4;
                for (const auto &H:graphs) {
                    small+=sign(g,2)<=0;
                    assert(F.meet==H.meet);
                    if (H.edges==F.edges) {
                        // Same equality relation gives the equivariant edge map.
                        // Matching incidence columns give a vertex bijection.
                        assert(H.equal==F.equal && H.incidences==F.incidences);
                        ++usual;
                    } else {
                        assert(H.matching && F.paths && F.edges==2*H.edges);
                        ++split;
                        split2+=H.edges==2;
                    }
                }
                graphs.push_back(F);
            }
        }
        cout<<"p="<<p<<" q="<<q<<" denominator="<<r<<" T="<<T
            <<" eligible="<<eligible<<" rejected_iii="<<excluded
            <<" comparisons="<<usual+split<<" gap_le_2="<<small
            <<" a="<<usual<<" b="<<split<<" b_h2="<<split2
            <<" triangle_pairs="<<tri<<" claw_pairs="<<claw<<endl;
        total+=usual+split;
        exceptional+=split;
    }
    assert(total==1957338 && exceptional==15477);
    cout<<"Real fields passed "<<total<<" comparisons, "<<exceptional<<" splits."<<endl;
}
