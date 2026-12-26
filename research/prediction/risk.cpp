// Cox/Efron refits for grouped patient-bootstrap repeated cross-validation.
// Compile as C++17 with -O3. Use -fopenmp to parallelise independent draws.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>
using namespace std;

constexpr int REPEATS=10, FOLDS=5, P=10;
constexpr double LAMBDA=1.0;
struct Patient {
    int t, event, stage;
    double x[P];
    int fold[REPEATS];
};
struct Model {
    int p, active[P];
};
struct Row {
    // a = [1, x_j, x_j*x_k, j<=k], in fixed column order for a given model
    double a[1+P+P*(P+1)/2];
};
struct Outcome {
    double ll=0, grad[P]={}, inf[P][P]={};
};
template<int K>
struct Cox {
    static constexpr int Q=1+K+K*(K+1)/2;
    vector<Row> r;
    Cox(const vector<Patient>& data, const Model& m):r(data.size()) {
        for(int i=0;i<(int)data.size();i++) {
            double* a=r[i].a;
            a[0]=1;
            for(int j=0;j<K;j++) a[1+j]=data[i].x[m.active[j]];
            int q=1+K;
            for(int j=0;j<K;j++) for(int k=0;k<=j;k++) a[q++]=a[1+j]*a[1+k];
        }
    }
    inline double lp(int i,const double *b) const {
        double u=0;
        for(int j=0;j<K;j++) u+=r[i].a[j+1]*b[j];
        return u;
    }
    Outcome evaluate(const vector<Patient>& d, const vector<int>& tr, const vector<int>& w, const double *b) const {
        Outcome z;
        double S[Q]={};
        for(int l=0;l<(int)tr.size();) {
            const int t=d[tr[l]].t;
            double death[Q]={};
            int m=0;
            do {
                const int i=tr[l++];
                const double *a=r[i].a;
                const double v=lp(i,b), wt=exp(v)*w[i];
                for(int q=0;q<Q;q++) S[q]+=wt*a[q];
                if(d[i].event) {
                    m+=w[i];
                    z.ll+=w[i]*v;
                    for(int j=0;j<K;j++) z.grad[j]+=w[i]*a[j+1];
                    for(int q=0;q<Q;q++) death[q]+=wt*a[q];
                }
            } while(l<(int)tr.size() && d[tr[l]].t==t);
            // Exact Efron terms for an expanded sample. Death multiplicity
            // contributes to both the tied-event count and its risk moments.
            for(int u=0;u<m;u++) {
                double frac=double(u)/m;
                double den=S[0]-frac*death[0], inv=1/den;
                z.ll-=log(den);
                double mean[K];int q=1+K;
                for(int j=0;j<K;j++) {
                    mean[j]=(S[1+j]-frac*death[1+j])*inv;
                    z.grad[j]-=mean[j];
                    for(int k=0;k<=j;k++,q++)
                        z.inf[j][k]+=(S[q]-frac*death[q])*inv-mean[j]*mean[k];
                }
            }
        }
        for(int j=0;j<K;j++){
            z.ll-=0.5*LAMBDA*b[j]*b[j];
            z.inf[j][j]+=LAMBDA;
            z.grad[j]-=LAMBDA*b[j];
        }
        return z;
    }
    bool fit(const vector<Patient>& d, const vector<int>& tr, const vector<int>& w, double *b) const {
        // Start at zero. Cholesky with step-halving and bounded Newton steps.
        fill(b,b+K,0.);
        auto z=evaluate(d,tr,w,b);
        for(int step=0;step<60;step++) {
            double delta[K]={},maxgrad=0;
            for(int j=0;j<K;j++) {
                maxgrad=max(maxgrad,abs(z.grad[j]));
                double g=z.grad[j];
                for(int k=0;k<=j;k++) {
                    double v=z.inf[j][k];
                    for(int a=0;a<k;a++) v-=z.inf[j][a]*z.inf[k][a];
                    if(k==j) {
                        if(!(v>0)) return false;
                        z.inf[j][j]=sqrt(v);
                    } else {
                        z.inf[j][k]=v/z.inf[k][k];
                        g-=z.inf[j][k]*delta[k];
                    }
                }
                delta[j]=g/z.inf[j][j];
            }
            double maxabs=0;
            for(int j=K-1;j>=0;j--) {
                for(int k=j+1;k<K;k++) delta[j]-=z.inf[k][j]*delta[k];
                delta[j]/=z.inf[j][j];
                maxabs=max(maxabs,abs(delta[j]));
            }
            if(maxabs<1.e-7 || maxgrad<1.e-8) return true;
            double bnew[K], a=1.5/max(1.5,maxabs);
            for(;;a*=0.5) {
                if(a<1.e-10) return false;
                for(int j=0;j<K;j++) bnew[j]=b[j]+a*delta[j];
                auto next=evaluate(d,tr,w,bnew);
                if(isfinite(next.ll) && next.ll>=z.ll-1.e-10) {
                    z=next;
                    copy(bnew,bnew+K,b);
                    break;
                }
            }
        }
        return false;
    }
    bool predict(const vector<Patient>& d,const vector<int>& tr,const vector<int>& te,
                 const vector<int>& w,vector<double>& scores) const {
        double b[K];
        if(!fit(d,tr,w,b)) return false;
        // Breslow baseline cumulative hazard over the training interval.
        double risk=0,base=0;
        for(int a=0;a<(int)tr.size();) {
            int day=d[tr[a]].t,events=0;
            do {
                int i=tr[a++];
                risk+=w[i]*exp(lp(i,b));
                events+=d[i].event*w[i];
            } while(a<(int)tr.size() && day==d[tr[a]].t);
            base+=events/risk;
        }
        for(int i:te) scores[i]+=-expm1(-base*exp(lp(i,b)))/REPEATS;
        return true;
    }
};

struct RNG {
    mt19937_64 g;
    explicit RNG(uint64_t seed):g(seed){}
    uint64_t draw(uint64_t m) {
        uint64_t u;
        do {u=g();} while(u<(-m)%m);
        return u%m;
    }
    void mix(vector<int>& a) {
        for(int j=int(a.size())-1;j>0;j--) swap(a[j],a[draw(j+1)]);
    }
};

int main() {
    int n,B,threads,paired;uint64_t seed;
    if(!(cin>>n>>B>>threads>>paired>>seed)) return 1;
    vector<Patient> d(n);
    for(auto &p:d) {
        cin>>p.t>>p.event>>p.stage;
        for(double &v:p.x) cin>>v;
        for(int &f:p.fold) cin>>f;
    }
    if(!cin) return 2;
    // Python passed all rows already sorted by decreasing time.
    for(int j=1;j<n;j++) if(d[j-1].t<d[j].t) return 3;
    // Paired analysis (paired=1) uses 6 core covariates including stroma.
    // Expanded analysis (paired=0) also includes MSI and differentiation.
    Cox<6> c(d,{6,{0,1,2,3,4,5}});
    Cox<7> ca(d,{7,{0,1,2,3,4,5,8}}),ce(d,{7,{0,1,2,3,4,5,9}});
    Cox<8> cae(d,{8,{0,1,2,3,4,5,8,9}}),m(d,{8,{0,1,2,3,4,5,6,7}});
    Cox<9> ma(d,{9,{0,1,2,3,4,5,6,7,8}}),me(d,{9,{0,1,2,3,4,5,6,7,9}});
    Cox<10> mae(d,{10,{0,1,2,3,4,5,6,7,8,9}});
    vector<vector<double>> out(B+1,vector<double>(5*n));
    vector<int> errs(B+1);
    #pragma omp parallel for num_threads(threads) schedule(dynamic,2)
    for(int rep=0;rep<=B;rep++) {
        RNG rng(seed+rep);
        vector<int> w(n,0),strata[2],index,fold(n),train,test;
        if(rep==0) fill(w.begin(),w.end(),1);
        else for(int j=0;j<n;j++) ++w[rng.draw(n)];
        for(int j=0;j<n;j++) if(w[j]) {
            strata[d[j].event].push_back(j);
            index.push_back(j);
        }
        vector<double> s[4];for(auto& a:s) a.resize(n);
        for(int r=0;r<REPEATS;r++) {
            if(rep==0) {
                for(int i:index) fold[i]=d[i].fold[r];
            } else {
                // Each death stratum and censoring stratum is shuffled at
                // patient level. Each patient's copies always move together.
                int pos=int(rng.draw(FOLDS));
                for(auto& ids:strata) {
                    rng.mix(ids);
                    for(int id:ids) fold[id]=(pos++)%FOLDS;
                }
            }
            for(int f=0;f<FOLDS;f++) {
                train.clear();test.clear();
                for(int i:index) (fold[i]==f?test:train).push_back(i);
                bool ok;
                if(paired)
                   ok=c.predict(d,train,test,w,s[0]) && ca.predict(d,train,test,w,s[1]) &&
                      ce.predict(d,train,test,w,s[2]) && cae.predict(d,train,test,w,s[3]);
                else
                   ok=m.predict(d,train,test,w,s[0]) && ma.predict(d,train,test,w,s[1]) &&
                      me.predict(d,train,test,w,s[2]) && mae.predict(d,train,test,w,s[3]);
                if(!ok) errs[rep]++;
            }
        }
        for(int j=0;j<n;j++) {
            out[rep][j]=w[j];
            for(int k=0;k<4;k++)out[rep][(k+1)*n+j]=s[k][j];
        }
    }
    if(accumulate(errs.begin(),errs.end(),0))return 4;
    // Return transient weights and predictions via the process pipe.
    cout<<setprecision(16);
    for(auto& v:out){for(double a:v)cout<<a<<' ';cout<<'\n';}
}
