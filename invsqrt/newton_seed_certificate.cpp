// INV-038: exact full normalized-domain Newton certificate.
// g++ -O3 -std=c++17 invsqrt/newton_seed_certificate.cpp -o /tmp/inv038
// python invsqrt/newton_seed_partition.py 14 | /tmp/inv038 14 monotone
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <vector>
#include <cstdlib>
using I=int64_t;using U=__uint128_t;using S=__int128_t;
const I L=1<<20,H=1<<22,D=1<<24,G=1<<25;const U C=U(1)<<35;
I isq(U x){I r=(I)sqrtl((long double)x);while(U(r+1)*(r+1)<=x)++r;while(U(r)*r>x)--r;return r;}
I nearroot(U c,I v){I q=isq(c*c/v);return q+(U(2*q+1)*(2*q+1)*v<=4*c*c);}
I near_div(S a,U den){return a>=0?I((U(a)+den/2)/den):-I((U(-a)+den/2)/den);}
int main(int argc,char**argv){
    if(argc!=2&&argc!=3)return 2;bool monotone=argc==3;
    int b=atoi(argv[1]);if(b<13||b>15)return 2;
    const I W=I(1)<<(25-b);U cs=U(1)<<(b+18),den=U(1)<<(3*b-4);
    U l=C*(10*D-9),h=C*(10*D+9);l*=l;h*=h;U dd=U(10*D)*(10*D);
    I a,step,next=L,rows=0,bad=0,coll=0,codec_bad=0,mincorr=0,maxcorr=0,last=G+1,wx=0,minseed=G,maxseed=0;
    I minprev=(1<<b),repairs=0,rises=0,prevj=(1<<b),maxfiber=0;std::vector<I> fibers((1<<b)+1);
    long double worst=0;
    while(std::cin>>a>>step){
        if(a!=next||step<=0||a+step>H)return 3;next=a+step;rows++;
        I y0=nearroot(cs,a),y1=nearroot(cs,a+step);
        I bias=near_div(S(3)*step*step*(y0+1),U(64)*a*a);
        for(I v=a;v<a+step;v++){
            I j=near_div(S(y0-bias)*step-S(y0-y1)*(v-a),U(step)<<8);
            rises+=j>prevj;prevj=j;
            if(j>minprev){repairs++;if(monotone)j=minprev;}
            minprev=std::min(minprev,j);fibers[j]++;
            I seed=j*W;S residual=(S(1)<<(2*b+20))-S(v)*j*j;
            I corr=near_div(S(j)*residual,den);
            I q=std::min(G-1,seed+corr);corr=q-seed;
            mincorr=std::min(mincorr,corr);maxcorr=std::max(maxcorr,corr);
            minseed=std::min(minseed,j);maxseed=std::max(maxseed,j);
            U d=dd*v;I lo=isq(l/d);lo+=(U(lo)*lo*d<l);I hi=isq(h/d);
            bad+=q<lo||q>hi;coll+=q>=last;last=q;
            I z=corr+W;I top=(j-1)*W+(z&(W-1));I extra=z/W;
            codec_bad+=j<1||j>(1<<b)||z<0||z>=2*W||top+W*extra!=q||top<0||top>=G;
            long double F=(long double)C/sqrtl(v);long double er=fabsl(q-F)*D/F;
            if(er>worst){worst=er;wx=v;}
        }
    }
    if(next!=H)return 4;maxfiber=*std::max_element(fibers.begin(),fibers.end());
    std::cout<<"b="<<b<<" rows="<<rows<<" points="<<H-L<<" bad="<<bad<<" collisions="<<coll<<" codec_bad="<<codec_bad
      <<" corr=["<<mincorr<<","<<maxcorr<<"] seed=["<<minseed<<","<<maxseed<<"] repairs="<<repairs<<" rises="<<rises
      <<" maxfiber="<<maxfiber<<" worst="<<(double)worst<<" wx="<<wx<<"\n";
    return bad||coll||codec_bad?1:0;
}
