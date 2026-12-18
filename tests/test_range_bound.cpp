#define GNC_BUILD_LIB
#include "../src/gnc.cpp"
#include <cassert>
#include <cmath>
#include <random>
int main() {
    std::mt19937 rng(173921);
    const double penalty=-std::log2(1.0-4095.0/(1u<<20));
    size_t accepted=0,rejected=0;
    for (unsigned trial=0;trial<800;++trial) {
        BinRangeEncoder enc;
        std::vector<std::pair<u16,int>> bits;
        double ideal=0;
        for (unsigned j=0;j<20+trial*2;++j) {
            u16 p=trial<8?8:static_cast<u16>(8+rng()%4081);
            int b=trial<8?0:rng()%2;
            bits.emplace_back(p,b);
            ideal-=std::log2((b?4096-p:p)/4096.0);
            enc.encode_bit(p,b);
        }
        if(!enc.safe) {++rejected;continue;}
        enc.finish();
        assert(8.0*enc.out.size()<=ideal+bits.size()*penalty+40.00001);
        BinRangeDecoder dec(enc.out.data(),enc.out.size());
        for(auto [p,b]:bits)assert(dec.decode_bit(p)==b);
        ++accepted;
    }
    assert(accepted>0&&rejected>0);
    std::cout<<"range bound: "<<accepted<<" accepted, "<<rejected<<" rejected, all accepted roundtrip and bound verified\n";
}
