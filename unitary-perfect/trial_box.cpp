// Enumerate every unitary perfect number with all maximal prime powers <= B.
// Build: c++ -O3 -std=c++17 unitary_box_check.cpp -o unitary_box_check
// Run: ./unitary_box_check 1000000000000
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <deque>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
using u64 = std::uint64_t;

using I = std::int64_t;
constexpr I scale = 1000000000000LL, log2floor=693147180550LL, log2ceil=693147180561LL;
constexpr int L=6;
constexpr std::array<I,L> price = {scale/8,scale/17,scale/37,scale/79,scale/181,scale/421};
using Scores=std::array<I,L>;
I upper_log(u64 q) {
    I t=scale, s=0;
    for(int i=1;i<=19;++i) {
        t/=q;
        if(i%2) s+=t/i+1; else s-=t/i;
    }
    return s;
}
I lower_log(u64 q) {
    I t=scale, s=0;
    for(int i=1;i<=20;++i) {
        t/=q;
        if(i%2) s+=t/i; else s-=t/i+1;
    }
    return s;
}
struct Option {
    u64 q;
    int twos=0;
    bool prepared=false;
    I lower=0;
    Scores score={},best={};
    std::vector<std::pair<int,int>> odd;
};
struct Prime {
    u64 p;
    std::vector<Option> options;
    int chosen = 0, incoming = 0;
    Scores optional={};
    bool listed=false;
};

class Search {
    u64 B;
    std::vector<int> trial;
    std::deque<Prime> base;
    std::unordered_map<u64,int> id;
    std::vector<int> active;
    int a;
    Scores start{};
    std::vector<int> early;
    u64 nodes=0, all_nodes=0, hits=0;

    int index(u64 p) {
        auto old=id.find(p);
        if(old!=id.end()) return old->second;
        int i=static_cast<int>(base.size());
        id.emplace(p,i);
        base.push_back(Prime{p,{}});
        for(u64 q=p;q<=B;) {
            base[i].options.push_back(Option{q});
            if(q>B/p) break;
            q*=p;
        }
        auto& b=base[i];
        for(int j=static_cast<int>(b.options.size())-1;j>=0;--j) {
            Option& opt=b.options[j];
            opt.twos=__builtin_ctzll(opt.q+1);
            opt.lower=lower_log(opt.q);
            I up=upper_log(opt.q);
            for(int k=0;k<L;++k) {
                opt.score[k]=up-price[k]*opt.twos;
                opt.best[k]=(j+1==(int)b.options.size()?opt.score[k]:std::max(opt.score[k],b.options[j+1].best[k]));
                if(j==0) b.optional[k]=std::max(I(0),opt.best[k]);
            }
        }
        return i;
    }
    // trial contains every prime up to sqrt(B+1). All remainders are prime.
    std::vector<std::pair<int,int>> factor_odd(u64 n) {
        std::vector<std::pair<int,int>> f;
        for(int p : trial) {
            if(static_cast<u64>(p)*p>n) break;
            if(n%p) continue;
            int v=0;
            do { ++v; n/=p; } while(n%p==0);
            f.emplace_back(index(p),v);
        }
        if(n>1) f.emplace_back(index(n),1);
        return f;
    }
    void prepare(Option& op) {
        if(op.prepared) return;
        u64 n=op.q+1;
        n >>= op.twos;
        op.prepared=true;
        op.odd=factor_odd(n);
    }
    bool add(const std::vector<std::pair<int,int>>& f) {
        bool ok=true;
        for(auto [i,v]:f) {
            auto& p=base[i];
            if(!p.listed) { active.push_back(i); p.listed=true; }
            p.incoming+=v;
            int maximum=p.chosen?p.chosen:static_cast<int>(p.options.size());
            if(p.incoming>maximum) ok=false;
        }
        return ok;
    }
    void undo(const std::vector<std::pair<int,int>>& f, std::size_t old_size) {
        for(auto [i,v]:f) base[i].incoming-=v;
        while(active.size()>old_size) { base[active.back()].listed=false;active.pop_back(); }
    }
    void visit(int available) {
        ++nodes;
        Scores test=start;
        I lower=lower_log(u64(1)<<a);
        int next=-1, fewest=std::numeric_limits<int>::max(), required=0;
        bool all_balanced=true;
        for(int i:active) {
            const Prime& p=base[i];
            if(p.chosen==-1) {
                for(int k=0;k<L;++k) test[k]-=p.optional[k];
                continue;
            }
            const Scores& cur = p.chosen ? p.options[p.chosen-1].score : p.options[p.incoming-1].best;
            for(int k=0;k<L;++k) test[k]+=cur[k]-p.optional[k];
            if(p.chosen) {
                lower+=p.options[p.chosen-1].lower;
                if(p.incoming!=p.chosen) all_balanced=false;
            } else {
                ++required;
                if(required>available) return;
                int slack=static_cast<int>(p.options.size())-p.incoming;
                if(slack<fewest || (slack==fewest && p.p>base[next].p)) {
                    fewest=slack; next=i;
                }
            }
        }
        if(lower>log2ceil || *std::min_element(test.begin(),test.end())<log2floor) return;
        bool voluntary=false;
        for(int i:early) if(!base[i].chosen) { next=i; voluntary=!base[i].listed; break; }
        if(next<0) {
            if(available==0 && all_balanced) {
                ++hits;
                std::vector<std::pair<u64,int>> result;
                for(int i:active) if(base[i].chosen>0) result.emplace_back(base[i].p,base[i].chosen);
                std::sort(result.begin(),result.end());
                std::cout<<"solution 2^"<<a;
                for(auto [p,e]:result) std::cout<<" * "<<p<<"^"<<e;
                std::cout<<std::endl;
            }
            return;
        }
        Prime& p=base[next];
        if(voluntary) {
            p.listed=true;
            active.push_back(next);
            p.chosen=-1;
            visit(available);
            p.chosen=0;
            ++required;
        }
        for(int e=std::max(1,p.incoming);e<=static_cast<int>(p.options.size());++e) {
            Option& op=p.options[e-1];
            prepare(op);
            if(op.twos+required-1>available) continue;
            p.chosen=e;
            std::size_t old_size=active.size();
            if(add(op.odd)) visit(available-op.twos);
            undo(op.odd,old_size);
            p.chosen=0;
        }
        if(voluntary) { active.pop_back(); p.listed=false; }
    }
public:
    explicit Search(u64 bound): B(bound) {
        if(B<2 || B>10000000000000000ULL) throw std::runtime_error("supported B: 2 to 10^16");
        int limit=1;
        while(static_cast<u64>(limit)*limit<B+1) ++limit;
        std::vector<bool> prime(limit+1,true);
        for(int p=2;p<=limit;++p) {
            if(!prime[p]) continue;
            trial.push_back(p);
            if(static_cast<u64>(p)*p<=static_cast<u64>(limit)) {
                for(int j=p*p;j<=limit;j+=p) prime[j]=false;
            }
        }
    }
    void run(int first, int last) {
        std::vector<int> small;
        // At p>500 we have log(1+1/p)<1/500 and the smallest price is 1/421.
        // Thus all possible optional bonuses vanish there, even with log rounding.
        for(int p=3;p<=500 && (u64)p<=B;++p) {
            bool prime=true; for(int j=2;j*j<=p;++j) if(p%j==0) {prime=false;break;}
            if(prime) small.push_back(index(p));
        }
        for(int p:{3,5,7}) if((u64)p<=B) early.push_back(index(p));
        for(a=1;(u64(1)<<a)<=B;++a) {
            if(a<first || a>last) continue;
            nodes=0;
            for(int k=0;k<L;++k) {
                start[k]=upper_log(u64(1)<<a)+price[k]*(a+1);
                for(int i:small) start[k]+=base[i].optional[k];
            }
            auto seed=factor_odd((u64(1)<<a)+1);
            if(add(seed)) visit(a+1);
            undo(seed,0);
            all_nodes+=nodes;
            std::cout<<"a="<<a<<" nodes="<<nodes<<" prime-bases="<<base.size()<<std::endl;
        }
        std::cout<<"B="<<B<<" range="<<first<<".."<<last<<" nodes="<<all_nodes<<" solutions="<<hits<<std::endl;
    }
};
int main(int argc,char** argv) {
    Search s(argc<2?1000000000000ULL:std::stoull(argv[1]));
    s.run(argc<3?1:std::stoi(argv[2]), argc<4?63:std::stoi(argv[3]));
}
