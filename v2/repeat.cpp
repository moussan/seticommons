// Extra seeds for the post-freeze stability test. Reuse the frozen detector.
#define main archived_detector_entry
#include "search.cpp"
#undef main
int main(){
    ifstream in("series.dat");Star s;int n;ofstream out("replicates.csv");
    out<<"kic,split,period,seed,m0,m1,m2,m3,m4,m5\n";
    while(in>>s.id>>s.role>>s.R>>s.g>>s.d>>n){
        s.v.clear();s.valid.clear();int c0=0;
        for(int j=0;j<n;j++){
            int c;double t,f;in>>c>>t>>f;if(!j)c0=c;
            s.v.resize(c-c0+1);s.v.back()={t,f};s.valid.push_back(c-c0);
        }
        if(s.role=="control")continue;
        for(int i:s.valid){
            auto& x=s.v[i];x.base=baseline(s.v,i);x.hit=detect(s.v,i,x.base);
        }
        double k=.1;
        for(int P:{20,100}){
            double mass=pow(10.,s.g)*s.R*s.R/27420.;
            double a=cbrt(1.3271244e20*pow(P*86400./(2*pi),2))/(6.957e8*s.R)*cbrt(mass);
            for(int seed=1;seed<=8;seed++){
                mt19937_64 gen(1000000000ULL*s.id+1000000*P+10000+seed);
                auto U=[&](){return (gen()>>11)*0x1.0p-53;};
                int h[6]={};
                for(int r=0;r<8192;r++){
                    double b=U()*(1+k),phase=U()*P;
                    double half=P/(2*pi)*asin(sqrt(((1+k)*(1+k)-b*b)/(a*a-b*b)));
                    int m=0;
                    for(double t=s.v.front().t+phase-P;t<=s.v.back().t+half+dt/2;t+=P){
                        if(t<s.v.front().t-half-dt/2)continue;
                        m+=s.inject(t,half,P,a,b,k,P==20?1.:.75);
                    }
                    assert(m<=5);h[m]++;
                }
                out<<s.id<<','<<s.role<<','<<P<<','<<seed;
                for(int z:h)out<<','<<z;
                out<<'\n';
            }
        }
    }
}
