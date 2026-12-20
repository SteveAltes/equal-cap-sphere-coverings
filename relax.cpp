// Search heuristic for the spherical covering problem, not a verifier.
// Research direction: Steve and Remy Altes. Math and code: Perplexity Computer.
// g_i = N/2 (1 - distance to the ith face), the density needed by face i.
// Minimize t subject to g_i <= t with an augmented Lagrangian.  Analytically
// minimize in t for each call. Keep the face list constant in one run.
#include <algorithm>
#include <cmath>
#include <vector>
using namespace std;
struct V {
    double x,y,z;
    V operator+(V b)const{return{x+b.x,y+b.y,z+b.z};}
    V operator-(V b)const{return{x-b.x,y-b.y,z-b.z};}
    V operator*(double c)const{return{x*c,y*c,z*c};}
    V &operator+=(V b){return *this=*this+b;}
    double dot(V b)const{return x*b.x+y*b.y+z*b.z;}
    double sq()const{return dot(*this);}
    V cross(V b)const{return{y*b.z-z*b.y,z*b.x-x*b.z,x*b.y-y*b.x};}
};
struct F{int a,b,c;};
using VV=vector<V>;
double ip(const VV &a,const VV &b){
    double r=0;
    for(int i=0;i<(int)a.size();++i)r+=a[i].dot(b[i]);
    return r;
}
void axpy(VV &a,double c,const VV &b){
    for(int i=0;i<(int)a.size();++i)a[i]+=b[i]*c;
}
struct Work {
    int n,m;
    const F* f;
    VV p,u,l;
    vector<double> inv,lambda,G,W,Q;
    double eps,peak;
    int repulsion=0;
    int calls=0;
    Work(int n,int m,const F *f): n(n),m(m),f(f),p(n),u(m),l(m),inv(n),lambda(m,1),G(m),W(m),Q(m){}
    double calc(const VV &x,VV &g){
        calls++;
        for(int i=0;i<n;++i){
            inv[i]=1/sqrt(x[i].sq());
            p[i]=x[i]*inv[i];
            g[i]={};
        }
        if(repulsion){
            double res=0,fac=4./n;
            for(int a=0;a<n;++a){
                V ga={};V A=p[a];
                for(int b=0;b<a;++b){
                    V d=A-p[b]; double iv=1./(d.sq()+0.0000001);
                    double v=iv*fac;
                    if(repulsion>=2)v*=v;
                    if(repulsion>=4)v*=v;
                    res+=v;
                    V h=d*(2*repulsion*v*iv);
                    g[b]+=h;
                    ga=ga-h;
                }
                g[a]+=ga;
            }
            for(int i=0;i<n;++i)g[i]=(g[i]-p[i]*p[i].dot(g[i]))*inv[i];
            return res;
        }
        double t=0;
        peak=-1;
        for(int j=0;j<m;++j){
            auto [a,b,c]=f[j];
            V A=p[a],B=p[b],C=p[c],e=B-A,d=C-A, cr=e.cross(d);
            double cm=1/sqrt(cr.sq()+1e-70);
            V nor=cr*cm;
            u[j]=nor;
            // gradient of signed support wrt the three vertices is the face
            // normal times the respective barycentric weight of the foot.
            double wa=B.cross(C).dot(nor)*cm,wb=C.cross(A).dot(nor)*cm;
            l[j]={wa,wb,1-wa-wb};
            double h=A.dot(nor);
            G[j]=(0.5*n)*(1-h); peak=max(peak,G[j]);
            Q[j]=G[j]+eps*lambda[j];
            t+=Q[j];
        }
        t=t/m-eps;
        int old=m;
        for(;;){
            int k=0; double s=0;
            for(double q:Q){if(q>t){s+=q-t; k++;}}
            if(k==old||!k) break;
            t+=(s-eps*m)/k;
            old=k;
        }
        double s=0;
        for(int j=0;j<m;++j){
            double w=max(Q[j]-t,0.0)/eps;
            W[j]=w;
            s+=w*w;
            auto [a,b,c]=f[j];
            V v=u[j]*(-.5*n*w/m);
            g[a]+=v*l[j].x;
            g[b]+=v*l[j].y;
            g[c]+=v*l[j].z;
        }
        for(int i=0;i<n;++i)g[i]=(g[i]-p[i]*p[i].dot(g[i]))*inv[i];
        return t+(.5*eps/m)*s;
    }
    int opt(VV &x,int it,double tol){
        constexpr int M=9;
        VV g(n),z(n),h(n),v(n);
        VV S[M],Y[M];double rho[M],alpha[M];
        for(int i=0;i<M;++i){S[i].resize(n);Y[i].resize(n);}
        int used=0,last=-1;
        double scale=0.6*eps, val=calc(x,g);
        for(int k=0;k<it;++k){
            if(ip(g,g)<tol*tol)break;
            v=g;
            for(int j=0;j<used;++j){
                int a=(last+M-j)%M;
                alpha[a]=rho[a]*ip(S[a],v); axpy(v,-alpha[a],Y[a]);
            }
            for(V& e:v)e=e*scale;
            for(int j=used-1;j>=0;--j){
                int a=(last+M-j)%M;
                double beta=rho[a]*ip(Y[a],v);
                axpy(v,alpha[a]-beta,S[a]);
            }
            double step=1, slope=ip(v,g);
            if(!(slope>0))break;
            double trial;
            for(int j=0;;++j){
                for(int i=0;i<n;++i)z[i]=x[i]-v[i]*step;
                trial=calc(z,h);
                if(trial<=val-1e-4*step*slope)break;
                if(j>17){calc(x,g);return k;}
                double rat=.5*step*slope/(trial-val+step*slope);
                step*=max(.1,min(.55,rat));
            }
            int a=(last+1)%M;
            for(int i=0;i<n;++i){S[a][i]=z[i]-x[i];Y[a][i]=h[i]-g[i];}
            double yy=ip(Y[a],Y[a]),sy=ip(S[a],Y[a]);
            if(sy>1e-29 && sy>1e-14*yy){
                used=min(used+1,M); last=a;
                rho[a]=1/sy;scale=sy/yy;
            }else{used=0;scale=.6*eps;}
            x.swap(z);g.swap(h);val=trial;
        }
        return it;
    }
};
extern "C" int repel(int n,V* x,int e,int it,double tol){
    Work w(n,0,nullptr);
    VV z(x,x+n);
    w.repulsion=e;w.eps=0.18/n;
    w.opt(z,it,tol);
    copy(w.p.begin(),w.p.end(),x);
    return w.calls;
}
extern "C" int relax(int n,V* x,int m,F* f,int stages,double* ep,int* its,double* tol,
                      double* stats,double* mult){
    Work w(n,m,f);
    VV z(x,x+n);
    for(int i=0;i<m;++i)w.lambda[i]=mult[i];
    for(int k=0;k<stages;++k){
        w.eps=ep[k];
        w.opt(z,its[k],tol[k]);
        w.lambda=w.W;
        z=w.p;
        stats[k]=w.peak;
    }
    copy(z.begin(),z.end(),x);
    copy(w.lambda.begin(),w.lambda.end(),mult);
    return w.calls;
}
