// Independent exact check of the NEW centers using the polar polytope.
// This program never reads a facet list, the optimizer or the angular bounds.
// Research direction: Steve Altes and Remy Altes.
// Mathematics, software, computation, initial review: Perplexity Computer.
// Compile: g++ -std=c++17 -O3 polar.cpp -lgmpxx -lgmp -o polar
// Run:     ./polar cases/115/centers.txt
#include <gmpxx.h>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

using Z = mpz_class;
struct P { Z x,y,z,w; };
struct V { Z x,y,z; };
static void require(bool ok, const char *msg) {
    if(!ok) throw std::runtime_error(msg);
}
static V cross(const P& p, const P& q) {
    return {p.y*q.z-p.z*q.y,p.z*q.x-p.x*q.z,p.x*q.y-p.y*q.x};
}
static Z dot(const P& p, const V& q) {
    return p.x*q.x+p.y*q.y+p.z*q.z;
}
static Z det(const P& a, const P& b, const P& c) {
    return dot(a,cross(b,c));
}

static bool bounded(const std::vector<P>& p) {
    // Find a positive dependency among four spanning normals: alternating
    // 3x3 minors are the coefficients. Positive rescalings are immaterial.
    int n = int(p.size());
    for(int a=0;a<n-3;a++) for(int b=a+1;b<n-2;b++)
    for(int c=b+1;c<n-1;c++) {
        int s = sgn(det(p[a],p[b],p[c]));
        if(s == 0) continue;
        for(int d=c+1;d<n;d++) {
            if(sgn(det(p[a],p[b],p[d])) != -s) continue;
            if(sgn(det(p[a],p[c],p[d])) !=  s) continue;
            if(sgn(det(p[b],p[c],p[d])) != -s) continue;
            return true;
        }
    }
    return false;
}

static void polar(const char *path) {
    std::ifstream in(path);
    require(in.good(),"cannot open centers file");
    std::vector<P> p;
    P a;
    while(in>>a.x) {
        require(bool(in>>a.y>>a.z>>a.w),"incomplete row");
        require(a.w>0 && a.x*a.x+a.y*a.y+a.z*a.z==a.w*a.w,"not unit");
        p.push_back(a);
    }
    require(in.eof(),"unparsed data");
    int n=int(p.size());
    require(n>=4 && bounded(p),"no spanning positive dependency found");
    std::vector<std::vector<V>> cp(n,std::vector<V>(n));
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) cp[i][j]=cross(p[i],p[j]);
    Z den=0,num=1;
    long long tried=0, singular=0, feasible=0;
    for(int i=0;i<n-2;i++) for(int j=i+1;j<n-1;j++) for(int k=j+1;k<n;k++) {
        ++tried;
        // Solve P_l dot x = w_l for l in {i,j,k} by Cramer's rule.
        const V &u=cp[j][k], &v=cp[k][i], &w=cp[i][j];
        Z D = dot(p[i],u);
        if(D==0){ ++singular; continue; }
        V t{p[i].w*u.x+p[j].w*v.x+p[k].w*w.x,
            p[i].w*u.y+p[j].w*v.y+p[k].w*w.y,
            p[i].w*u.z+p[j].w*v.z+p[k].w*w.z};
        if(D<0){ D=-D; t.x=-t.x; t.y=-t.y; t.z=-t.z; }
        bool ok=true;
        for(int l=0;l<n;l++) {
            if(dot(p[l],t)>p[l].w*D) {ok=false;break;}
        }
        if(!ok) continue;
        ++feasible;
        Z norm=t.x*t.x+t.y*t.y+t.z*t.z;
        Z square=D*D;
        // The maximum squared norm of a polar vertex equals den/num.
        if(norm*num>den*square) { den=norm; num=square; }
    }
    require(tried==1LL*n*(n-1)*(n-2)/6 && den>0,"bad enumeration");
    mpq_class cosine2(num,den);
    cosine2.canonicalize();
    std::cout<<n<<' '<<tried<<' '<<singular<<' '<<feasible<<' '<<cosine2<<'\n';
}

int main(int argc, char *argv[]) {
    try {
        require(argc>1,"give one or more centers files");
        for(int i=1;i<argc;i++) polar(argv[i]);
    } catch (const std::exception &e) {
        std::cerr<<"REJECT: "<<e.what()<<"\n";
        return 1;
    }
    return 0;
}
