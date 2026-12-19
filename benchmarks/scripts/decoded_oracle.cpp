// Reference implementation over fully decoded FASTA; intentionally independent
// of the archive library. Every tested value is written, not XOR-reduced.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>
using u64=std::uint64_t;
static u64 hash64(u64 x) {
    x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
    x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);
}
static unsigned base(char c) {
    switch(c){case 'A':case 'a':return 0;case 'C':case 'c':return 1;
    case 'G':case 'g':return 2;case 'T':case 't':return 3;default:return 4;}
}
static std::vector<std::string> load(const char* path) {
    std::ifstream in(path);if(!in) throw std::runtime_error("cannot open FASTA");
    std::vector<std::string> x;std::string line;
    while(std::getline(in,line)){
        if(!line.empty()&&line.back()=='\r')line.pop_back();
        if(line.empty())continue;
        if(line[0]=='>')x.emplace_back();else if(!x.empty())x.back()+=line;
    }
    return x;
}
int main(int argc,char** argv) {
    if(argc<4)return 2;
    std::string op=argv[1];auto seq=load(argv[2]);std::ofstream out(argv[3]);
    if(!out||seq.empty())return 2;
    out<<std::setprecision(17);
    size_t m=seq.size(),L=seq[0].size();
    if(op=="sketch") {
        unsigned k=std::stoul(argv[4]);size_t s=std::stoull(argv[5]);u64 mask=(1ULL<<(2*k))-1;
        for(const auto& str:seq) {
            std::vector<u64> heap;
            std::unordered_set<u64> seen;
            u64 f=0,r=0;unsigned valid=0;
            for(char ch:str) {
                unsigned b=base(ch);
                if(b==4){f=r=0;valid=0;continue;}
                f=((f<<2)|b)&mask;r=(r>>2)|(u64(3-b)<<(2*(k-1)));
                if(valid<k)++valid;
                if(valid<k)continue;
                u64 h=hash64(std::min(f,r));
                if(heap.size()<s) {
                    if(seen.insert(h).second){heap.push_back(h);std::push_heap(heap.begin(),heap.end());}
                } else if(h<heap.front()&&seen.find(h)==seen.end()) {
                    seen.erase(heap.front());std::pop_heap(heap.begin(),heap.end());
                    heap.back()=h;std::push_heap(heap.begin(),heap.end());seen.insert(h);
                }
            }
            std::sort(heap.begin(),heap.end());
            for(size_t i=0;i<heap.size();++i){if(i)out<<' ';out<<heap[i];}out<<'\n';
        }
    } else {
        for(auto& row:seq)if(row.size()!=L)throw std::runtime_error("expected equal lengths");
        if(op=="dist") {
            std::vector<u64>d(m*m);
            for(size_t i=0;i<m;++i)for(size_t j=i+1;j<m;++j) {
                u64 n=0;auto a=seq[i].data(),b=seq[j].data();
                for(size_t p=0;p<L;++p)n+=a[p]!=b[p];
                d[i*m+j]=d[j*m+i]=n;
            }
            for(size_t i=0;i<m;++i){for(size_t j=0;j<m;++j){if(j)out<<' ';out<<d[i*m+j];}out<<'\n';}
        } else if(op=="sfs"||op=="fst") {
            // Complete canonical panels used in the comparative timing experiment.
            double pair_sum=0,dxy=0,num=0,h1sum=0,h2sum=0;
            u64 ts=0,tv=0;
            u64 S=0,single=0,doub=0,rare=0,common=0,fix=0,shared=0,priv1=0,priv2=0,polyp=0;
            size_t n1=m/2,n2=m-n1;
            for(size_t p=0;p<L;++p) {
                std::array<u64,4> c{},a{},b{};
                for(size_t i=0;i<m;++i){unsigned z=base(seq[i][p]);if(z>=4)throw std::runtime_error("noncanonical");++c[z];++(i<n1?a[z]:b[z]);}
                u64 maxc=*std::max_element(c.begin(),c.end());
                if(maxc==m)continue;
                ++S;unsigned ref=base(seq[0][p]);for(unsigned z=0;z<4;++z)if(z!=ref&&c[z]){if((ref^z)==2)++ts;else ++tv;}u64 minor=m-maxc;single+=minor==1;doub+=minor==2;rare+=double(minor)/m<.05;common+=double(minor)/m>=.05;
                u64 sq=0;for(auto q:c)sq+=q*q;pair_sum+=(double(m)*m-sq)/2;
                double sx=0,sy=0,cross=0;size_t ka=0,kb=0;
                for(size_t z=0;z<4;++z){double x=double(a[z])/n1,y=double(b[z])/n2;sx+=x*x;sy+=y*y;cross+=x*y;ka+=a[z]>0;kb+=b[z]>0;}
                double xx=double(n1)/(n1-1)*(1-sx),yy=double(n2)/(n2-1)*(1-sy),dd=1-cross;
                dxy+=dd;num+=dd-(xx+yy)/2;h1sum+=xx;h2sum+=yy;
                fix+=ka==1&&kb==1&&cross<1e-12;shared+=ka>=2&&kb>=2;priv1+=ka>=2&&kb==1;priv2+=kb>=2&&ka==1; ++polyp;
            }
            if(op=="fst")out<<num/dxy<<' '<<dxy/L<<' '<<h1sum/L<<' '<<h2sum/L<<' '<<fix<<' '<<shared<<' '<<priv1<<' '<<priv2<<' '<<polyp<<'\n';
            else {
                double a1=0,a2=0;for(size_t i=1;i<m;++i){a1+=1./i;a2+=1./(i*i);}
                double k=pair_sum/(double(m)*(m-1)/2),tw=S/a1;
                double e1=((m+1.)/(3*(m-1))-1/a1)/a1;
                double e2=(2*(double(m)*m+m+3)/(9*m*(m-1))-(m+2.)/(m*a1)+a2/(a1*a1))/(a1*a1+a2);
                double taj=(k-tw)/std::sqrt(e1*S+e2*S*(S-1));
                out<<S<<' '<<k/L<<' '<<tw/L<<' '<<taj<<' '<<single<<' '<<doub<<' '<<rare<<' '<<common<<' '<<(tv?double(ts)/tv:0.)<<'\n';
            }
        } else if(op=="search") {
            std::string q=argv[4];unsigned d=std::stoul(argv[5]);
            for(size_t p=0;p+q.size()<=L;++p)for(size_t i=0;i<m;++i){
                unsigned mm=0;for(size_t j=0;j<q.size()&&mm<=d;++j)mm+=seq[i][p+j]!=q[j];
                if(mm<=d)out<<p<<' '<<i<<'\n';
            }
        } else return 2;
    }
}
