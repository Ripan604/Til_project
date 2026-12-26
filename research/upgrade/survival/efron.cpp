// Penalised Cox partial likelihood. S and E are columns 0 and 1.
// At each failure day, pooled moments within grade groups are scaled
// by the event-time interaction. Multiplicities are exact replications.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <cstdint>
#include <limits>
#ifdef _WIN32
#include <io.h>
#include <fcntl.h>
#endif
#include <omp.h>
using namespace std;
constexpr int M=14;
using Vec=array<double,M>;
using Mat=array<Vec,M>;
struct Person {double t,death,group; Vec x;int grade;};
struct Moments {
    double n;
    Vec a;
    Mat b;
    void add(const Vec& x,double w,int k) {
        n+=w;
        for(int i=0;i<k;i++){
            const double m=x[i]*w;
            a[i]+=m;
            for(int j=0;j<=i;j++) b[i][j]+=m*x[j];
        }
    }
    void accum(const Moments& o,double w,int k) {
        n+=w*o.n;
        for(int i=0;i<k;i++){
            a[i]+=w*o.a[i];
            for(int j=0;j<=i;j++) b[i][j]+=w*o.b[i][j];
        }
    }
};
struct Block {int lo,hi; bool reset;double g;};
struct Spec {
    int n,k,d,p,kind;
    double ridge;
    vector<Person> people;
    vector<int> order;
    vector<Block> blocks;
    void prepare(){
        p=k+d;
        for(int i=0;i<n;i++){
            order.push_back(i);
            people[i].grade=int(people[i].x[0]) + (d>1 ? 4*int(people[i].x[1]) : 0);
        }
        stable_sort(order.begin(),order.end(),[&](int i,int j){
            if(people[i].group!=people[j].group) return people[i].group < people[j].group;
            return people[i].t > people[j].t;
        });
        int lo=0;
        while(lo<n){
            int hi=lo+1;
            const auto &z=people[order[lo]];
            while(hi<n && people[order[hi]].group==z.group && people[order[hi]].t==z.t) hi++;
            bool reset=lo==0 || people[order[lo-1]].group!=z.group;
            blocks.push_back(Block{lo,hi,reset,kind?double(z.t>730.5):log((z.t+30.0)/395.25)});
            lo=hi;
        }
    }
};
struct Calc {
    double ll;
    Vec u;
    Mat I;
};
Calc evaluate(const Spec& m,const int32_t *f,const Vec& beta) {
    const int p=m.p, d=m.d, k=m.k;
    const int ng=d>1?16:4;
    Moments groups[16];
    Calc out{};
    for(const auto &block:m.blocks){
        if(block.reset) for(int l=0;l<ng;l++) groups[l]=Moments{};
        const double g=block.g;
        Moments evt{};
        int D=0;
        for(int ii=block.lo;ii<block.hi;ii++){
            int i=m.order[ii];
            if(!f[i])continue;
            const auto &z=m.people[i];
            double eta=0;for(int a=0;a<k;a++) eta+=beta[a]*z.x[a];
            groups[z.grade].add(z.x,exp(eta)*f[i],k);
            if(z.death){
                for(int a=0;a<d;a++)eta+=g*z.x[a]*beta[k+a];
                evt.add(z.x,exp(eta)*f[i],k);
                out.ll+=eta*f[i];D+=f[i];
                for(int a=0;a<k;a++)out.u[a]+=f[i]*z.x[a];
                for(int a=0;a<d;a++)out.u[k+a]+=f[i]*g*z.x[a];
            }
        }
        if(!D) continue;
        Moments risk{};
        for(int l=0;l<ng;l++) if(groups[l].n){
            double v=0;
            if(d)v+=beta[k]*(l%4);
            if(d>1)v+=beta[k+1]*(l/4);
            risk.accum(groups[l],exp(g*v),k);
        }
        for(int j=0;j<D;j++){
            double q=double(j)/D, s=risk.n-q*evt.n;
            if(!(s>0.0) || !isfinite(s)){out.ll=-INFINITY;return out;}
            out.ll-=log(s);
            const double scale=1.0/s;
            Vec mu{};
            for(int a=0;a<k;a++)mu[a]=(risk.a[a]-q*evt.a[a])*scale;
            for(int a=0;a<d;a++)mu[k+a]=mu[a]*g;
            for(int a=0;a<p;a++)out.u[a]-=mu[a];
            for(int a=0;a<k;a++) for(int b=0;b<=a;b++)
                out.I[a][b]+=(risk.b[a][b]-q*evt.b[a][b])*scale - mu[a]*mu[b];
            for(int a=0;a<d;a++){
                for(int b=0;b<k;b++){
                    int h=max(a,b),l=min(a,b);
                    out.I[k+a][b]+=g*((risk.b[h][l]-q*evt.b[h][l])*scale - mu[a]*mu[b]);
                }
                for(int b=0;b<=a;b++)
                    out.I[k+a][k+b]+=g*g*((risk.b[a][b]-q*evt.b[a][b])*scale - mu[a]*mu[b]);
            }
        }
    }
    for(int j=k;j<p;j++){
        out.ll-=m.ridge*.5*beta[j]*beta[j];
        out.u[j]-=m.ridge*beta[j];
        out.I[j][j]+=m.ridge;
    }
    for(int a=0;a<p;a++)for(int b=0;b<a;b++)out.I[b][a]=out.I[a][b];
    return out;
}
bool solve(Mat a,Vec u,Vec& s,int p) {
    // Square-root factorisation of the observed information matrix.
    for(int i=0;i<p;i++){
        for(int j=0;j<=i;j++){
            double val=a[i][j];
            for(int k=0;k<j;k++)val-=a[i][k]*a[j][k];
            if(i==j){
                if(!(val>1.e-9) || !isfinite(val))return false;
                a[i][j]=sqrt(val);
            }
            else a[i][j]=val/a[j][j];
        }
        double t=u[i];for(int k=0;k<i;k++)t-=a[i][k]*u[k];
        u[i]=t/a[i][i];
    }
    for(int i=p-1;i>=0;i--){
        double t=u[i];for(int k=i+1;k<p;k++)t-=a[k][i]*s[k];
        s[i]=t/a[i][i];
    }
    return true;
}
double vmax(const Vec &x,int p){double m=0.;for(int j=0;j<p;j++)m=max(m,abs(x[j]));return m;}
void fit(const Spec& m,const int32_t *f,double *z){
    Vec beta{}, step{};
    Calc cur=evaluate(m,f,beta);
    const int p=m.p;
    z[0]=3;
    for(int it=0;it<50;it++){
        z[1]=it;
        if(!isfinite(cur.ll)||!solve(cur.I,cur.u,step,p)){z[0]=1;break;}
        if(vmax(cur.u,p)<=1.e-8 && vmax(step,p)<1.e-7){
            z[0]=0;
            break;
        }
        bool good=false;
        for(double gamma=1.;gamma>=1.e-8;gamma*=.5) {
            Vec candidate=beta;
            for(int j=0;j<p;j++)candidate[j]+=gamma*step[j];
            if(vmax(candidate,p)>30.0)continue;
            Calc next=evaluate(m,f,candidate);
            if(isfinite(next.ll) && next.ll>=cur.ll-1.e-10){beta=candidate;cur=next;good=true;break;}
        }
        if(!good){z[0]=2;break;}
    }
    z[2]=cur.ll;z[3]=vmax(cur.u,p);
    for(int i=0;i<p;i++){
        z[4+i]=beta[i];
        z[4+p+i]=cur.u[i];
        for(int j=0;j<p;j++)z[4+2*p+i*p+j]=cur.I[i][j];
    }
}
int main(){
#ifdef _WIN32
    _setmode(_fileno(stdin), _O_BINARY); _setmode(_fileno(stdout), _O_BINARY);
#endif
    int32_t head[6];
    if(fread(head,sizeof(int32_t),6,stdin)!=6)return 1;
    Spec model{};
    model.n=head[0];model.k=head[1];model.d=head[2];model.kind=head[3];model.ridge=head[4];
    const int n=model.n, B=head[5],p=model.k+model.d;
    if(B<1 || B>10001 || n<1 || n>1000 || p>M || model.d<0 || model.d>2)return 2;
    for(int i=0;i<n;i++){
        double meta[3];Vec x{};
        if(fread(meta,8,3,stdin)!=3 || fread(x.data(),8,model.k,stdin)!=size_t(model.k))return 3;
        if(x[0]<0 || x[0]>3 || floor(x[0])!=x[0] || x[1]<0 || x[1]>3 || floor(x[1])!=x[1])return 4;
        model.people.push_back({meta[0],meta[1],meta[2],x,0});
    }
    model.prepare();
    vector<int32_t> cnt(B*n);
    if(fread(cnt.data(),4,B*n,stdin)!=cnt.size())return 5;
    const int stride=4+2*p+p*p;
    vector<double> values(B*stride);
    #pragma omp parallel for schedule(dynamic,8) num_threads(2)
    for(int b=0;b<B;b++)fit(model,&cnt[b*n],&values[b*stride]);
    return fwrite(values.data(),8,values.size(),stdout)==values.size()?0:6;
}
