// Exploratory short-period check. No candidate removal or class probability fitting.
#include <fstream>
#include <vector>
#include <array>
#include <algorithm>
#include <numeric>
#include <cmath>
#include <set>
#include <string>
using namespace std;
struct Sample {double t,y;};
int main(){
    ifstream flags("flagged.csv"),in("series.dat");string line;
    getline(flags,line);set<int> ids;
    while(getline(flags,line))ids.insert(stoi(line));
    ofstream out("fold.csv");out.precision(11);
    out<<"kic,period_days,n_train,n_test,train_r2,test_r2,shorter_test_r2,longer_test_r2\n";
    int k,n,c;double r,g,d;string role;
    while(in>>k>>role>>r>>g>>d>>n){
        vector<Sample> v(n);for(auto& x:v)in>>c>>x.t>>x.y;
        if(!ids.count(k))continue;
        double t0=v.front().t;
        for(auto& x:v)x.t-=t0;
        for(int i=0,j;i<n;i=j){
            vector<double> block;
            for(j=i;j<n && int(v[j].t/2)==int(v[i].t/2);j++)block.push_back(v[j].y);
            sort(block.begin(),block.end());
            double level=(block[block.size()/2]+block[(block.size()-1)/2])/2;
            for(int z=i;z<j;z++)v[z].y=v[z].y/level-1;
        }
        int cut=count_if(v.begin(),v.end(),[](Sample x){return x.t<46;});
        auto fit=[&](double freq,bool check){
            array<double,32> sums{};array<int,32> counts{};
            auto bin=[&](double t){return int(t*freq*32)%32;};
            for(int i=0;i<cut;i++){int j=bin(v[i].t);sums[j]+=v[i].y;counts[j]++;}
            for(int j=0;j<32;j++)sums[j]/=max(1,counts[j]);
            double flat=0,err=0;
            for(int i=check?cut:0;i<(check?n:cut);i++){
                double e=v[i].y-sums[bin(v[i].t)];
                flat+=v[i].y*v[i].y;err+=e*e;
            }
            return 1-err/flat;
        };
        double best=-1,f=0;
        for(int j=250;j<=10000;j++){
            double z=fit(j*.001,false);
            if(z>best){best=z;f=j*.001;}
        }
        double center=f;
        for(int j=-50;j<=50;j++){
            double freq=center+j*.00002,z=fit(freq,false);
            if(z>best){best=z;f=freq;}
        }
        out<<k<<','<<1/f<<','<<cut<<','<<n-cut<<','<<best<<','<<fit(f,true)<<','<<fit(f/.99,true)<<','<<fit(f/1.01,true)<<'\n';
    }
}
