#define main unchanged_v2_driver
#include "search.cpp"
#undef main
struct Window{bool near=false,eligible=false,hit=false;int quality=-1,low=-1;double residual=99;};
int main(){
    ifstream in("series.dat");ofstream f("pairs.csv");
    f<<"kic,t,off,near,off_near,core,off_core,paired,obs,negative,expected,physical,quality,off_quality,low,off_low,offset,off_offset\n";f.precision(13);
    int id,n;double d,P,T,D,A,b,k;
    while(in>>id>>d>>P>>T>>D>>A>>b>>k>>n){
        vector<Point> v(n);vector<int> q(n);double first=1e6,last=-1;
        for(int i=0;i<n;i++){
            auto &x=v[i];in>>x.t>>x.f>>q[i];
            if(q[i] || x.t<0)x.f=0;
            if(x.f){first=min(first,x.t);last=max(last,x.t);}
        }
        assert(in && last>first && b<1+k);
        for(int i=0;i<n;i++)if(v[i].f){
            v[i].base=baseline(v,i);v[i].hit=detect(v,i,v[i].base);
        }
        auto window=[&](double t){
            Window w; double best=1;
            for(int i=0;i<n;i++){
                double delta=v[i].t-t;
                if(abs(delta)>.06)continue;
                if(abs(delta)<=.02 && abs(delta)<best){best=abs(delta);w.quality=q[i]!=0;}
                if(!v[i].f)continue;
                if(abs(delta)<abs(w.residual))w.residual=delta;
                w.near|=abs(delta)<=.02;
                if(!v[i].base)continue;
                int low=0;
                for(int j=i-2;j<=i+2;j++){
                    if(!v[j].f){low=-1;break;}
                    low+=1-v[j].f/v[i].base>=.005;
                }
                w.low=max(w.low,low);
                w.eligible|=low>=0;
                w.hit|=v[i].hit;
            }
            return w;
        };
        auto inject_control=[&](double t,bool normalized){
            auto u=v;
            double half=D/48,speed=sqrt((1+k)*(1+k)-b*b)/half;
            double factor=normalized?A/1e6/overlap(b,k):1;
            for(auto& x:u)if(x.f && abs(x.t-t)<=half+dt/2){
                double loss=0;
                for(int j=-4;j<=4;j++)loss+=overlap(hypot(b,(x.t-t+j*dt/9)*speed),k);
                x.f*=1-d*factor*loss/9;
            }
            for(int i=0;i<n;i++)if(u[i].f && abs(u[i].t-t)<=.06 && !v[i].hit && detect(u,i,baseline(u,i)))return true;
            return false;
        };
        double shift=round(.5*P/dt)*dt;
        for(double t=T+ceil((first-T)/P)*P;t+shift<=last;t+=P){
            auto x=window(t),y=window(t+shift);
            bool paired=x.near && y.near && x.eligible && y.eligible;
            f<<id<<','<<t<<','<<t+shift<<','<<x.near<<','<<y.near<<','<<x.eligible<<','<<y.eligible<<','<<paired<<','<<x.hit<<','<<y.hit<<','<<inject_control(t+shift,true)<<','<<inject_control(t+shift,false)<<','<<x.quality<<','<<y.quality<<','<<x.low<<','<<y.low<<','<<x.residual<<','<<y.residual<<'\n';
        }
    }
    assert(in.eof());
}
