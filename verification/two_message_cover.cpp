#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>

namespace {

constexpr double infinity = std::numeric_limits<double>::infinity();

double low(double x) { return std::nextafter(x, -infinity); }
double high(double x) { return std::nextafter(x, infinity); }

struct Interval {
    double lo, hi;
    Interval(double x = 0) : lo(x), hi(x) {}
    Interval(double l, double h) : lo(l), hi(h) {}
};

Interval operator+(Interval a, Interval b) { return {low(a.lo + b.lo), high(a.hi + b.hi)}; }
Interval operator-(Interval a, Interval b) { return {low(a.lo - b.hi), high(a.hi - b.lo)}; }
Interval operator-(Interval a) { return {-a.hi, -a.lo}; }
Interval operator*(Interval a, Interval b) {
    const std::array<double, 4> p {a.lo*b.lo, a.lo*b.hi, a.hi*b.lo, a.hi*b.hi};
    return {low(*std::min_element(p.begin(),p.end())), high(*std::max_element(p.begin(),p.end()))};
}
Interval operator/(Interval a, Interval b) {
    return a * Interval(low(1/b.hi), high(1/b.lo));
}
Interval sq(Interval a) {
    double lo = a.lo <= 0 && a.hi >= 0 ? 0 : std::min(a.lo*a.lo,a.hi*a.hi);
    double hi = std::max(a.lo*a.lo,a.hi*a.hi);
    return {std::max(0., low(lo)), high(hi)};
}
Interval root(Interval a) {
    return {std::max(0., low(std::sqrt(std::max(0.,a.lo)))), high(std::sqrt(a.hi))};
}
double middle(Interval a) { return a.lo + (a.hi-a.lo)*.5; }
double absmax(Interval a) { return std::max(std::abs(a.lo),std::abs(a.hi)); }

using V = std::array<Interval, 3>;
using Cut = std::array<Interval, 4>;

constexpr int signs[4][3] {{1,1,1},{1,-1,-1},{-1,1,-1},{-1,-1,1}};
const Interval invsqrt3 = Interval(1)/root(Interval(3));
const Interval third = Interval(1)/Interval(3);
const Interval sqrt2 = root(Interval(2));

std::pair<std::array<Cut, 5>, int> cuts(std::array<Interval,4> L) {
    std::array<Cut, 5> output{};
    for (int j=0;j<4;++j) {
        output[j][0] = L[j];
        for (int k=0;k<3;++k) output[j][k+1] = signs[j][k]*invsqrt3*L[j];
    }
    for (auto ell:L) if (ell.lo<=0) return {output,4};
    Interval S;
    std::array<Interval,4> p;
    for (int j=0;j<4;++j) {
        p[j] = Interval(1)/L[j];
        S = S+p[j];
    }
    Interval delta = third;
    for (auto& v:p) {
        v=v/S;
        delta=delta-sq(v);
    }
    if (delta.lo<=0) return {output,4};
    Interval denominator;
    for (int j=0;j<4;++j) {
        const Interval s=root(sq(p[j]-third)+2*third*delta);
        const Interval w=p[j]+s;
        denominator=denominator+p[j]*s;
        output[4][0]=output[4][0]+w;
        for (int k=0;k<3;++k) output[4][k+1]=output[4][k+1]+signs[j][k]*invsqrt3*w;
    }
    denominator=S*denominator;
    if (denominator.lo<=0) return {output,4};
    output[4][0]=output[4][0]-4*third;
    for(auto& v:output[4]) v=v/denominator;
    return {output,5};
}

struct Node {
    int axis, sign;
    double p,q,h;
    V center{};
    double radius{};
    std::array<Cut,5> upper{};
    int cut_count;
    std::array<std::unique_ptr<Node>,4> children{};
    Node(int axis_,int sign_,double p_,double q_,double h_)
      : axis(axis_), sign(sign_), p(p_), q(q_), h(h_) {
        center[axis]=sign;
        center[(axis+1)%3]=p;
        center[(axis+2)%3]=q;
        Interval norm=root(Interval(1)+sq(Interval(p))+sq(Interval(q)));
        for (auto& v:center) v=v/norm;
        radius = (sqrt2*Interval(h)).hi;
        std::array<Interval,4> L;
        for (int j=0;j<4;++j) {
            Interval raw;
            for (int k=0;k<3;++k) raw=raw+signs[j][k]*center[k];
            const Interval bound = Interval(1)+invsqrt3*raw+radius;
            L[j]=std::min(2.,bound.hi);
        }
        auto result=cuts(L);
        upper=result.first;
        cut_count=result.second;
    }
};

std::array<std::unique_ptr<Node>,6> make_root() {
    std::array<std::unique_ptr<Node>,6> out;
    for(int i=0;i<6;++i) out[i]=std::make_unique<Node>(i/2,i%2?1:-1,0,0,1);
    return out;
}

auto roots = make_root();
double rejected[5]{};

bool check(Node& node, const double* x, const double* half, const double* u,
           double threshold, int depth, int max_depth, std::uint64_t& visited) {
    ++visited;
    Interval subtraction;
    Interval norm_u;
    for (int k=0;k<3;++k) {
        subtraction=subtraction-u[k]*node.center[k];
        norm_u=norm_u+sq(Interval(u[k]));
    }
    subtraction=subtraction+node.radius*root(norm_u);
    double upper = infinity;
    for (int j=0;j<node.cut_count;++j) {
        Interval bound = node.upper[j][0]+subtraction;
        for (int k=0;k<3;++k) {
            bound=bound+node.upper[j][k+1]*x[k];
            bound=bound+Interval(absmax(node.upper[j][k+1]))*half[k];
        }
        if (bound.hi<=threshold) return true;
        upper = std::min(upper,bound.hi);
    }
    if (depth==max_depth) {
        for(int k=0;k<3;++k) rejected[k]=middle(node.center[k]);
        rejected[3]=upper;
        rejected[4]=node.cut_count;
        return false;
    }
    for (int i=0;i<4;++i) {
        if (!node.children[i]) {
            const double h2 = node.h*.5;
            node.children[i]=std::make_unique<Node>(node.axis,node.sign,
                node.p+(i%2? h2 : -h2),node.q+(i/2? h2 : -h2),h2);
        }
        if (!check(*node.children[i],x,half,u,threshold,depth+1,max_depth,visited)) return false;
    }
    return true;
}

} // namespace

extern "C" int two_message_box(const double* x, const double* half, const double* u,
                               double threshold, int max_depth, std::uint64_t* visited) {
    *visited=0;
    for (auto& node:roots) {
        if (!check(*node,x,half,u,threshold,0,max_depth,*visited)) return 0;
    }
    return 1;
}

extern "C" void approximate_cuts(const double* a, double* out) {
    std::array<Interval,4> L;
    for (int j=0;j<4;++j) {
        double dot=0;
        for (int k=0;k<3;++k) dot+=signs[j][k]*a[k];
        L[j]=std::clamp(1.+dot*middle(invsqrt3),0.,2.);
    }
    auto result=cuts(L);
    for (int j=0;j<5;++j) {
        for (int k=0;k<4;++k) {
            out[4*j+k] = j<result.second ? middle(result.first[j][k]) : (k==0 ? 3. : 0.);
        }
    }
}

extern "C" void rejected_direction(double* out) { std::copy(rejected,rejected+5,out); }
