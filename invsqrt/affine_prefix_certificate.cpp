// INV-037 exact interval certificates and minimum dyadic prefix partition.
// Compile: g++ -O3 -std=c++17 invsqrt/affine_prefix_certificate.cpp -o /tmp/inv037
// Run: /tmp/inv037
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
using namespace std;
using U=__uint128_t;
using I=int64_t;
const I D=1<<24,V0=1<<20,V1=1<<22,G=1<<25;
const U C=U(1)<<35;

// sqrtl proposes an initial integer only; exact integer comparisons
// certify and correct it, including on boundary inputs.
I isq(U x) {
    I r=(I)sqrtl((long double)x);
    while(U(r+1)*(r+1)<=x)++r;
    while(U(r)*r>x)--r;
    return r;
}
I fl(I a,I b) { I q=a/b,r=a%b; return q-(r<0); }
I ce(I a,I b) { return -fl(-a,b); }
struct P { int q,lo,hi; };

// eta = 9/10. Exact integer intervals for real normalized phase.
vector<P> points() {
    vector<P> v;
    v.reserve(V1-V0);
    U lo=C*(10*D-9),hi=C*(10*D+9);
    lo*=lo;hi*=hi;
    U dd=U(10*D)*(10*D);
    for(I x=V0;x<V1;x++) {
        U den=dd*x;
        I l=isq(lo/den);
        if(U(l)*l*den<lo)++l;
        I h=isq(hi/den);
        I q=isq(C*C/x);
        if(U(2*q+1)*(2*q+1)*x<=4*C*C)++q;
        q=min(q,G-1);
        v.push_back({int(q),int(l),int(h)});
    }
    return v;
}

// All positive slopes, or just odd slopes, with exact separating cuts.
// v is ordered by increasing V. Floor(P/2^p) is the complemented low word.
bool fit(const vector<P>&v,int a,int e,int m,int p,I &count,
         I&chosen,I &intercept,bool odd) {
    I W=I(1)<<m,S=I(1)<<p,j=v[a].q/W,top=(j+1)*W-1;
    int L=e-a-1;
    vector<I>lo(e-a),hi(e-a);
    for(int i=a;i<e;i++) {
        I ql=max(j*W,I(v[i].lo)),qu=min(top,I(v[i].hi));
        if(ql>qu)return false;
        lo[i-a]=S*(top-qu);
        hi[i-a]=S*(top-ql+1)-1;
    }
    I bmin=1,bmax=W*S-1;
    if(L) {
        bmin=max(bmin,ce(lo.back()-hi.front(),L));
        bmax=min(bmax,fl(hi.back()-lo.front(),L));
    }
    if(!L) {
        chosen=1;intercept=(lo[0]+hi[0])/2;return true;
    }
    I step=odd?2:1,base=1;
    I kmin=max(I(0),ce(bmin-base,step)),kmax=fl(bmax-base,step);
    while(kmin<=kmax) {
        ++count;
        I k=kmin+(kmax-kmin)/2,B=step*k+base;
        I al=lo[0],au=hi[0];
        int il=0,iu=0;
        for(int z=1;z<=L;z++) {
            I l=lo[z]-B*z,u=hi[z]-B*z;
            if(l>al){al=l;il=z;}
            if(u<au){au=u;iu=z;}
        }
        if(al<=au){chosen=B;intercept=(al+au)/2;return true;}
        if(il==iu)return false;
        if(il>iu)
            kmin=max(k+1,ce(ce(lo[il]-hi[iu],il-iu)-base,step));
        else
            kmax=min(k-1,fl(fl(hi[iu]-lo[il],iu-il)-base,step));
    }
    return false;
}
struct Stats {
    I leaves=0,split=0,checks=0,points=0,minBminusS=1LL<<60,maxwidth=0;
    array<I,25> hist{};
};
void visit(const vector<P>&v,int a,int e,int m,int p,Stats& st,bool odd) {
    I B,A,S=I(1)<<p,W=I(1)<<m;
    if(fit(v,a,e,m,p,st.checks,B,A,odd)) {
        ++st.leaves;st.hist[m]++;st.points+=e-a;
        st.maxwidth=max(st.maxwidth,I(e-a));
        if(e-a>1)st.minBminusS=min(st.minBminusS,B-S);
        I pref=v[a].q/W;
        // Independent acceptance certificate, including the no-wrap bound.
        for(int z=0;z<e-a;z++) {
            I P0=A+B*z;
            if(P0<0||P0>=W*S||(odd&&!(B&1)))abort();
            I q=(pref+1)*W-1-P0/S;
            if(q<v[a+z].lo||q>v[a+z].hi||q/W!=pref)abort();
        }
        return;
    }
    if(m==0)abort();
    ++st.split;
    int w=1<<(m-1);
    // q decreases: split at first q < midpoint.
    int b=partition_point(v.begin()+a,v.begin()+e,[&](const P&t){
        return t.q>= (v[a].q/W)*W+w;
    })-v.begin();
    if(b>a)visit(v,a,b,m-1,p,st,odd);
    if(b<e)visit(v,b,e,m-1,p,st,odd);
}
int main() {
    auto v=points();
    if(!is_sorted(v.begin(),v.end(),[](const P&a,const P&b){
        return a.q>b.q;
    }))abort();
    for(bool odd:{true,false})for(int p=0;p<=10;p++) {
        Stats st;
        visit(v,0,(int)v.size(),24,p,st,odd);
        if(st.points!=V1-V0)abort();
        cout<<"odd="<<odd<<" p="<<p<<" leaves="<<st.leaves
            <<" splits="<<st.split<<" checks="<<st.checks
            <<" points="<<st.points<<" min(B-S)="<<st.minBminusS
            <<" max_bucket_size="<<st.maxwidth<<" hist=";
        for(int m=0;m<25;m++)if(st.hist[m])cout<<m<<":"<<st.hist[m]<<",";
        cout<<"\n"<<flush;
    }
}
