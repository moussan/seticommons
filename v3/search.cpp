#include <numeric>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <vector>
using namespace std;
constexpr double pi=3.141592653589793, dt=0.02043365;
struct Point {double t=0,f=0,base=0; bool hit=false;};
double med(double *a,int n){
    nth_element(a,a+n/2,a+n);
    return n%2?a[n/2]:(a[n/2]+*max_element(a,a+n/2))/2;
}
double baseline(const vector<Point>& v,int i){
    double s=0;
    for(int dir:{-1,1}){
        double a[21];int n=0;
        for(int j=32;j<=52;j++){
            int u=i+j*dir;
            if(u>=0 && u<int(v.size()) && v[u].f)a[n++]=v[u].f;
        }
        if(n<12)return 0;
        s+=med(a,n);
    }
    return s/2;
}
bool detect(const vector<Point>& v,int i,double base,int sign=1){
    if(!base)return false;
    int a=0,b=0;
    for(int j=i-2;j<=i+2;j++){
        if(!v[j].f)return false;
        double d=sign*(1-v[j].f/base);
        a+=d>=.005;b+=d>=.007;
    }
    return a>=4 && b>=3;
}
double overlap(double z,double k){
    if(z>=1+k)return 0;
    if(z<=1-k)return k*k;
    double x=(z*z+1-k*k)/(2*z),y=(z-x)/k;
    return (acos(clamp(x,-1.,1.))+k*k*acos(clamp(y,-1.,1.))-z*sqrt(max(0.,1-x*x)))/pi;
}
struct Star {
    int id;string role;double R,g,d; vector<Point> v;vector<int> valid;
    // local copies only where the artificial signal changes original SAP
    bool inject(double t0,double half,double P,double a,double b,double k,double scale){
        double h=half+dt/2;
        auto lo=lower_bound(valid.begin(),valid.end(),t0-h,[&](int i,double t){return v[i].t<t;});
        auto hi=upper_bound(lo,valid.end(),t0+h,[&](double t,int i){return t<v[i].t;});
        if(hi==lo)return false;
        vector<double> saved; saved.reserve(hi-lo);
        for(auto p=lo;p!=hi;p++){
            auto &r=v[*p]; saved.push_back(r.f);
            double sum=0;
            for(int j=-4;j<=4;j++){
                double s=sin(2*pi*(r.t-t0+dt*j/9)/P);
                sum+=overlap(sqrt(b*b+(a*a-b*b)*s*s),k);
            }
            r.f*=1-d*scale*sum/9;
        }
        bool found=false;
        for(auto p=lo;p!=hi;p++){
            int i=*p;
            if(v[i].hit || !v[i].base)continue;
            double base=(i-*lo>=32 || *(hi-1)-i>=32)?baseline(v,i):v[i].base;
            if(detect(v,i,base)){found=true;break;}
        }
        for(auto p=lo;p!=hi;p++)v[*p].f=saved[p-lo];
        return found;
    }
};
int main(){
    assert(abs(overlap(0,.1)-.01)<1e-12 && overlap(1.3,.2)==0);
    assert(abs(overlap(1,1)-(2./3-sqrt(3)/(2*pi)))<1e-12);
    vector<Point> test(121); for(auto& x:test)x.f=1;
    for(int j=58;j<=61;j++)test[j].f=.99;
    assert(detect(test,60,baseline(test,60)));test[59].f=0;assert(!detect(test,60,1));
    ifstream in("series.dat");ofstream obs("observed.csv"),hits("triggers.csv"),pairs("pairs.csv"),mc("draws.csv"),check("held.csv");
    obs<<"kic,split,eligible_centers,dip_centers,bright_centers\n";
    hits<<"kic,bkjd,central_deficit\n"; hits.precision(12);
    pairs<<"kic,bkjd,transit,shifted,max_low\n";pairs.precision(12);
    mc<<"kic,split,area,period,scale,pgeo,b_bin,n,m0,m1,m2,m3,m4,m5,anti_hits\n";mc.precision(13);
    check<<"kic,area,period,scale,n,always,independent,season\n";
    ofstream guard("long_only.csv");
    guard<<"kic,scale,pgeo,n,m0,m1,m2,m3,m4,m5\n"; guard.precision(13);
    ofstream dur("duration.csv");
    dur<<"kic,area,period,scale,duration_bin,n,recovered\n";
    Star s;int n;
    while(in>>s.id>>s.role>>s.R>>s.g>>s.d>>n){
        s.v.clear();s.valid.clear();int c0=0;
        for(int j=0;j<n;j++){
            int c;double t,f;in>>c>>t>>f;if(!j)c0=c;
            s.v.resize(c-c0+1);s.v.back()={t,f};s.valid.push_back(c-c0);
        }
        auto& v=s.v;
        int eligible=0,dips=0,bright=0;
        for(int i:s.valid){
            auto& x=v[i];x.base=baseline(v,i);
            if(!x.base)continue;
            eligible+=all_of(v.begin()+i-2,v.begin()+i+3,[](auto p){return p.f>0;});
            x.hit=detect(v,i,x.base);
            if(x.hit){hits<<s.id<<','<<x.t<<','<<1-x.f/x.base<<'\n';dips++;}
            bright+=detect(v,i,x.base,-1);
        }
        obs<<s.id<<','<<s.role<<','<<eligible<<','<<dips<<','<<bright<<'\n';
        if(s.role=="control"){
            double period=s.id==5794240?2.455240626:4.885525;
            for(double t=s.id==5794240?170.822:134.27571;t<v.back().t;t+=period){
                auto near=[&](double t,double tol,bool hit){return any_of(v.begin(),v.end(),[&](Point x){return abs(x.t-t)<=tol && (!hit||x.hit);});};
                double u=t+period/2;
                int low=-1;
                for(int i:s.valid)if(abs(v[i].t-t)<=.06 && v[i].base){
                    int count=0;
                    for(int j=i-2;j<=i+2;j++){
                        if(!v[j].f){count=-1;break;}
                        count+=v[j].f<=.995*v[i].base;
                    }
                    low=max(low,count);
                }
                if(near(t,.02,false)&&near(u,.02,false))pairs<<s.id<<','<<t<<','<<near(t,.06,true)<<','<<near(u,.06,true)<<','<<low<<'\n';
            }
            continue;
        }
        for(double k:{.1,.2})for(int P:{20,100})for(double scale:{1.,.75}){
            double mass=pow(10.,s.g)*s.R*s.R/27420.;
            double a=cbrt(1.3271244e20*pow(P*86400./(2*pi),2))/(6.957e8*s.R)*cbrt(mass);
            double geo=(1+k)/a;
            assert(a>1+k && v.back().t-v.front().t<96);
            for(int pass=0;pass<=(s.role=="hold");pass++){
                mt19937_64 gen(1000000000ULL*s.id+1000000*P+int(k*100)*10+pass);
                auto U=[&](){return (gen()>>11)*0x1.0p-53;};
                int N=pass?4096:8192, hist[4][6]={},anti[4]={},on=0,iid=0,season=0;
                int bins[6][2]={},longhist[6]={};
                for(int r=0;r<N;r++){
                    double x=U(),b=x*(1+k),phase=U()*P;
                    double half=P/(2*pi)*asin(sqrt(((1+k)*(1+k)-b*b)/(a*a-b*b)));
                    assert(2*half+53*dt<P);
                    int m=0,neg=0,bin=int(4*x);
                    for(double t=v.front().t+phase-P;t<=v.back().t+half+dt/2;t+=P){
                        if(t<v.front().t-half-dt/2)continue;
                        m+=s.inject(t,half,P,a,b,k,scale);
                        if(!pass && scale==1)neg+=s.inject(t,half,P,a,b,k,-scale);
                    }
                    int j=min(5,int(half*48)); // floor duration in hours, 5+ pooled
                    bins[j][0]++;bins[j][1]+=m>0;
                    assert(m<=5); longhist[j>=3?m:0]++; hist[bin][m]++;anti[bin]+=neg>0;
                    on+=m>0;iid+=U()<1-pow(.75,m);season+=(U()<.25 && m>0);
                }
                if(!pass && k==.1 && P==20){
                    guard<<s.id<<','<<scale<<','<<geo<<','<<N;
                    for(int z:longhist)guard<<','<<z;
                    guard<<'\n';
                }
                if(!pass)for(int j=0;j<6;j++)
                    dur<<s.id<<','<<k*k<<','<<P<<','<<scale<<','<<j<<','<<bins[j][0]<<','<<bins[j][1]<<'\n';
                if(pass)check<<s.id<<','<<k*k<<','<<P<<','<<scale<<','<<N<<','<<on<<','<<iid<<','<<season<<'\n';
                else for(int j=0;j<4;j++){
                    mc<<s.id<<','<<s.role<<','<<k*k<<','<<P<<','<<scale<<','<<geo<<','<<j<<','<<accumulate(hist[j],hist[j]+6,0);
                    for(int z:hist[j])mc<<','<<z;
                    mc<<','<<(scale==1?anti[j]:-1)<<'\n';
                }
            }
        }
    }
    assert(in.eof());
    return 0;
}
