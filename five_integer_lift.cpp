// Exact finite check for rounding integer margins on the five-length core graph.
// Build with c++ -std=c++17 -O2 five_integer_lift.cpp -o /tmp/ferrers-lift
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <vector>

using namespace std;
constexpr int sides = 4, edges = 13, dimension = 6;
using EdgeValues = array<int, edges>;
using Vector = array<int, dimension>;
using Margins = array<int, 2*sides>;

void require(bool test) {
    if (!test) throw logic_error("Certificate checker invariant failed");
}

struct Forest {
    array<int,2*sides> parent{};
    Forest() { iota(parent.begin(),parent.end(),0); }
    int root(int a) { return parent[a]==a ? a : parent[a]=root(parent[a]); }
    bool join(int a,int b) {
        a=root(a); b=root(b);
        if (a==b) return false;
        parent[a]=b; return true;
    }
};

struct Cycle {
    int mask{};
    Vector prefix{};
    EdgeValues edge{};
};

array<pair<int,int>,edges> endpoints;
vector<Cycle> cycles;
vector<int> cycle_at_mask(1<<edges, -1);
map<uint64_t,int> support_by_basis;
array<vector<int>,dimension+1> coordinate_sets;
array<long long,dimension+1> accepted_decompositions{}, modular_points{};
long long divisor_counts[7][10]{};

Margins margins(const EdgeValues& values) {
    Margins m{};
    for (int e=0;e<edges;++e) {
        auto [i,j]=endpoints[e];
        m[i]+=values[e]; m[sides+j]+=values[e];
    }
    return m;
}

void prepare_graph() {
    int count=0;
    for (int i=0;i<sides;++i) for (int j=0;j<sides && i+j<=4;++j)
        endpoints[count++]={i,j};
    require(count==edges);
    for (int m=0;m<1<<dimension;++m) coordinate_sets[__builtin_popcount(m)].push_back(m);
    for (int mask=1;mask<1<<edges;++mask) {
        Forest forest;
        Margins degree{};
        array<vector<int>,2*sides> incident;
        int redundant=0;
        for (int e=0;e<edges;++e) if (mask>>e&1) {
            auto [i,j]=endpoints[e]; j+=sides;
            ++degree[i]; ++degree[j]; incident[i].push_back(e); incident[j].push_back(e);
            if (!forest.join(i,j)) ++redundant;
        }
        if (redundant!=1 || any_of(degree.begin(),degree.end(),[](int d){return d!=0&&d!=2;})) continue;
        Cycle z; z.mask=mask;
        int initial=__builtin_ctz(mask), e=initial, vertex=endpoints[e].first, sign=1;
        do {
            z.edge[e]=sign; sign=-sign;
            const auto& adj=incident[vertex];
            e=adj[0]==e ? adj[1] : adj[0];
            auto [i,j]=endpoints[e]; j+=sides;
            vertex=vertex==i ? j : i;
        } while (e!=initial);
        require(margins(z.edge)==Margins{});
        int k=0;
        for (int i=0;i<3;++i) for (int j=0;i+j<3;++j,++k) {
            for (int t=0;t<edges;++t)
                if (endpoints[t].first<=i && endpoints[t].second<=j) z.prefix[k]+=z.edge[t];
        }
        if (*find_if(z.prefix.begin(),z.prefix.end(),[](int v){return v!=0;})<0) {
            for (int& v:z.edge)v=-v;
            for (int& v:z.prefix)v=-v;
        }
        cycles.push_back(z);
    }
    sort(cycles.begin(),cycles.end(),[](const Cycle& a,const Cycle& b){return a.prefix<b.prefix;});
    require(cycles.size()==39);
    for (int j=0;j<(int)cycles.size();++j) cycle_at_mask[cycles[j].mask]=j;
}

// The canonical cycle basis consists of the fundamental cycles of the
// first spanning forest in edge order. Nonzero fractional edges cannot be bridges.
void prepare_bases() {
    for (int mask=1;mask<1<<edges;++mask) {
        Forest forest;
        int tree=0, covered=0;
        vector<int> chords, ids;
        for (int e=0;e<edges;++e) if (mask>>e&1) {
            auto [i,j]=endpoints[e];
            if (forest.join(i,sides+j)) tree|=1<<e;
            else chords.push_back(e);
        }
        if (chords.empty()) continue;
        for (int e:chords) {
            int allowed=tree | (1<<e), id=-1;
            for (int t=0;t<(int)cycles.size();++t)
                if ((cycles[t].mask&allowed)==cycles[t].mask) { require(id==-1); id=t; }
            require(id!=-1); ids.push_back(id); covered|=cycles[id].mask;
        }
        if (covered!=mask) continue;
        uint64_t key=0;
        for (int id:ids) key |= uint64_t(1)<<id;
        require(support_by_basis.emplace(key,mask).second);
    }
}

map<Margins, vector<EdgeValues>> options_cache;
void fill_layer(int e, Margins& left, EdgeValues& table, vector<EdgeValues>& out) {
    if (e==edges) {
        if (left==Margins{}) out.push_back(table);
        return;
    }
    auto [i,j]=endpoints[e]; j+=sides;
    int upper=min(left[i],left[j]), lower=0;
    if (e+1==edges || endpoints[e+1].first!=i) lower=left[i];
    for (int x=lower;x<=upper;++x) {
        left[i]-=x; left[j]-=x; table[e]=x;
        fill_layer(e+1,left,table,out);
        left[i]+=x; left[j]+=x;
    }
}

const vector<EdgeValues>& choices(Margins wanted) {
    auto entry=options_cache.try_emplace(wanted);
    if (entry.second) {
        EdgeValues table{};
        fill_layer(0,wanted,table,entry.first->second);
        require(!entry.first->second.empty());
    }
    return entry.first->second;
}

bool fits(const EdgeValues& table,const EdgeValues& budget) {
    for (int i=0;i<edges;++i) if (table[i]>budget[i]) return false;
    return true;
}

struct Layer {
    EdgeValues numerator{};
    Margins required{};
};

using Options = vector<const EdgeValues*>;
bool finish(const vector<Options>& options, int at, EdgeValues& left,
            array<EdgeValues,dimension>& witness) {
    if (at+1==(int)options.size()) {
        witness[at]=left;
        return true;
    }
    for (const auto* table:options[at]) if (fits(*table,left)) {
        for (int e=0;e<edges;++e) left[e]-=(*table)[e];
        witness[at]=*table;
        if (finish(options,at+1,left,witness)) return true;
        for (int e=0;e<edges;++e) left[e]+=(*table)[e];
    }
    return false;
}

void test_layers(const array<Layer,dimension>& layers, int n, int den) {
    EdgeValues aggregate{};
    for (int l=0;l<n;++l) for (int e=0;e<edges;++e) aggregate[e]+=layers[l].numerator[e];
    for (int& x:aggregate) { require(x%den==0); x/=den; }
    vector<Options> options(n);
    for (int l=0;l<n;++l)
        for (const auto& opt:choices(layers[l].required))
            if (fits(opt,aggregate)) options[l].push_back(&opt);
    sort(options.begin(),options.end(),[](const auto& a,const auto& b){return a.size()<b.size();});
    EdgeValues remaining=aggregate;
    array<EdgeValues,dimension> witness{};
    if (!finish(options,0,remaining,witness)) {
        cout<<"Integral lift failed, denominator "<<den<<", layers "<<n<<"\n";
        for (int l=0;l<n;++l) {
            for (int x:layers[l].numerator) cout<<x<<' ';
            cout<<"\n";
        }
        cout.flush();
        exit(2);
    }
    // Independently check the returned integer witness, including the last layer.
    EdgeValues recovered{};
    vector<Margins> wanted, obtained;
    for (int l=0;l<n;++l) {
        wanted.push_back(layers[l].required);
        obtained.push_back(margins(witness[l]));
        for (int e=0;e<edges;++e) {
            require(witness[l][e]>=0);
            recovered[e]+=witness[l][e];
        }
    }
    sort(wanted.begin(),wanted.end()); sort(obtained.begin(),obtained.end());
    require(wanted==obtained && recovered==aggregate);
    ++accepted_decompositions[n];
}

struct Candidate {
    array<int,dimension> id{}, coefficient{};
    int k{}, den{};
    array<Layer,dimension> layers{};

    bool groups_ready=false;
    array<int,1<<dimension> support{};
    array<Layer,1<<dimension> group_value{};
    array<bool,1<<dimension> active{};

    void get_supports() {
        for (int group=1;group<(1<<k);++group) {
            uint64_t key=0;
            for (int i=0;i<k;++i) if (group>>i&1) key|=uint64_t(1)<<id[i];
            auto position=support_by_basis.find(key);
            support[group]=position==support_by_basis.end() ? 0 : position->second;
        }
        groups_ready=true;
    }

    void make_groups() {
        if (!groups_ready) get_supports();
        for (int group=1;group<(1<<k);++group) {
            active[group]=false;
            if (!support[group]) continue;
            Layer layer;
            bool strict=true;
            for (int e=0;e<edges;++e) if (support[group]>>e&1) {
                int x=0;
                for (int i=0;i<k;++i) if (group>>i&1) x+=coefficient[i]*cycles[id[i]].edge[e];
                x=(x%den+den)%den;
                if (!x) {strict=false;break;}
                layer.numerator[e]=x;
            }
            if (!strict) continue;
            layer.required=margins(layer.numerator);
            for (int& x:layer.required) {require(x%den==0); x/=den;}
            group_value[group]=layer;
            active[group]=true;
        }
    }

    void partition(int remaining,int n) {
        if (!remaining) { test_layers(layers,n,den); return; }
        int first=remaining&-remaining;
        for (int g=remaining;g;g=(g-1)&remaining)
            if ((g&first) && active[g]) {
                layers[n]=group_value[g];
                partition(remaining^g,n+1);
            }
    }

    void residues(int i,const Vector& value) {
        if (i==k) {
            for (int x:value) if (x%den) return;
            ++modular_points[k];
            make_groups();
            partition((1<<k)-1,0);
            return;
        }
        Vector next=value;
        for (int a=1;a<den;++a) {
            coefficient[i]=a;
            for (int j=0;j<dimension;++j) next[j]+=cycles[id[i]].prefix[j];
            residues(i+1,next);
        }
    }
};

void enumerate_bases(int level,int start,const array<int,64>& previous,Candidate& candidate) {
    for (int t=start;t<(int)cycles.size();++t) {
        int k=level+1, divisor=0;
        array<int,64> minors{};
        for (int mask:coordinate_sets[k]) {
            int val=0, sign=1;
            for (int bits=mask;bits;bits&=bits-1) {
                int i=__builtin_ctz(bits);
                val+=sign*cycles[t].prefix[i]*previous[mask^(1<<i)];
                sign=-sign;
            }
            minors[mask]=val;
            divisor=gcd(divisor,val);
        }
        if (divisor==0) continue;
        candidate.id[level]=t;
        {
            require(divisor<=8);
            ++divisor_counts[k][divisor];
            if (divisor>1) {
                candidate.k=k; candidate.den=divisor; candidate.groups_ready=false;
                candidate.residues(0,Vector{});
            }
        }
        if (k<dimension) enumerate_bases(k,t+1,minors,candidate);
    }
}

int main() {
    prepare_graph(); prepare_bases();
    array<int,64> minors{}; minors[0]=1;
    Candidate candidate;
    enumerate_bases(0,0,minors,candidate);
    for (int k=1;k<=6;++k) {
        cout<<"rank "<<k<<" independent bases by index:";
        for (int d=1;d<=8;++d) cout<<" "<<divisor_counts[k][d];
        cout<<"; modular points with nonzero coefficients "<<modular_points[k]<<"\n";
    }
    for (int n=1;n<=6;++n)
        cout<<n<<" fractional layers: "<<accepted_decompositions[n]<<" exact integral lifts\n";
    cout<<"distinct layer margin types "<<options_cache.size()<<"\n";
}
