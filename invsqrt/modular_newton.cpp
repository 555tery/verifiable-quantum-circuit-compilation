// INV-039: exact normalized-domain modular anchor experiment.
// g++ -O3 -std=c++17 invsqrt/modular_newton.cpp -o /tmp/inv039
// python invsqrt/newton_seed_partition.py 15 | /tmp/inv039 15 6 4 9 15 2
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
I rnd(S a,U den){S z=a+S(den/2);return z>=0?I(U(z)/den):-I((U(-z)+den-1)/den);}
I centered(I x,I M){return ((x+M/2)&(M-1))-M/2;}
struct Entry {I anchor,slope,coarse;};
std::vector<Entry> make(int b,int k,int deg,int p,int f,int cdeg){
 I h=I(1)<<(b-k);U K=U(1)<<(2*b+20);U denom=U(1)<<(3*b-4);
 std::vector<Entry> out((1<<b)+1);
 for(I base=(1<<(b-1));base<(1<<b);base+=h){
  I mid=base+h/2;std::vector<I> ca(deg+1),cc(cdeg+1),cs(3);
  U hp=1,mp=U(mid)*mid;
  for(int j=0;j<=std::max(deg,cdeg);j++){
   S n=S(K)*S(hp)*(j+1);if(j&1)n=-n;
   if(j<=deg)ca[j]=rnd(n*(I(1)<<p),mp);
   if(j<=cdeg)cc[j]=rnd(n,mp);
   hp*=h;mp*=mid;
  }
  cs[0]=rnd(S(mid)*mid*mid*(I(1)<<f),denom);
  cs[1]=rnd(S(3)*mid*mid*h*(I(1)<<f),denom);
  cs[2]=rnd(S(3)*mid*h*h*(I(1)<<f),denom);
  auto eval=[&](const std::vector<I>&c,I d){I x=c.back();for(int j=(int)c.size()-2;j>=0;j--)x=c[j]+rnd(S(x)*d,h);return x;};
  for(I a=base;a<=std::min(base+h-1,I(1)<<b);a++)out[a]={eval(ca,a-mid),eval(cs,a-mid),eval(cc,a-mid)};
  if(base+h==(1<<b))out[1<<b]={eval(ca,h/2),eval(cs,h/2),eval(cc,h/2)};
 }
 return out;
}
int main(int argc,char**argv){
 if(argc!=7)return 2;int b=atoi(argv[1]),k=atoi(argv[2]),degree=atoi(argv[3]),p=atoi(argv[4]),f=atoi(argv[5]),cd=atoi(argv[6]);
 if(b<13||b>15||k<5||k>8||degree<1||degree>5||p<0||p>10||f<0||f>16||cd<1||cd>2)return 2;
 auto tab=make(b,k,degree,p,f,cd);I W=I(1)<<(25-b),M=W;U cs=U(1)<<(b+18),den=U(1)<<(3*b-4);
 U l=C*(10*D-9),h=C*(10*D+9);l*=l;h*=h;U dd=U(10*D)*(10*D);
 I a,step,next=L,rows=0,bad=0,coll=0,codec_bad=0,decode_bad=0,mincorr=0,maxcorr=0,last=G+1,wx=0,minprev=1<<b,maxcoarse=0,maxr=0,maxdiff=0,rawbad=0;long double worst=0,maxanchorerr=0,maxslopeerr=0,maxprod_err=0;
 while(std::cin>>a>>step){
  if(a!=next||step<=0||a+step>H)return 3;next=a+step;rows++;
  I y0=nearroot(cs,a),y1=nearroot(cs,a+step);I bias=rnd(S(3)*step*step*(y0+1),U(64)*a*a);
  for(I v=a;v<a+step;v++){
   I j=rnd(S(y0-bias)*step-S(y0-y1)*(v-a),U(step)<<8);j=std::min(j,minprev);minprev=j;
   auto e=tab[j];I r=v-e.coarse;maxcoarse=std::max(maxcoarse,std::abs(r));
   I vrec=e.coarse+centered(v-e.coarse,M);decode_bad+=vrec!=v;
   I rfrac=centered((v<<p)-e.anchor,M<<p);I delta=(v<<p)-e.anchor;maxr=std::max(maxr,std::abs(rfrac));rawbad+=rfrac!=delta;
   I c=rnd(-S(e.slope)*rfrac,U(1)<<(p+f));I q=std::min(G-1,j*W+c);c=q-j*W;
   I exact=rnd(S(j)*((S(1)<<(2*b+20))-S(v)*j*j),den);
   maxdiff=std::max(maxdiff,std::abs(c-exact));
   mincorr=std::min(mincorr,c);maxcorr=std::max(maxcorr,c);
   U d=dd*v;I lo=isq(l/d);lo+=(U(lo)*lo*d<l);I hi=isq(h/d);
   bad+=q<lo||q>hi;coll+=q>=last;last=q;
   I z=c+W;I top=(j-1)*W+(z&(W-1));I extra=z/W;
   codec_bad+=z<0||z>=2*W||top+W*extra!=q||top<0||top>=G;
   long double F=(long double)C/sqrtl(v),er=fabsl(q-F)*D/F;
   if(er>worst){worst=er;wx=v;}
   long double root=(long double)(U(1)<<(2*b+20))/(j*j),slope=(long double)j*j*j/(long double)den;
   maxanchorerr=std::max(maxanchorerr,fabsl((long double)e.anchor/(I(1)<<p)-root));
   maxslopeerr=std::max(maxslopeerr,fabsl((long double)e.slope/(I(1)<<f)-slope));
   maxprod_err=std::max(maxprod_err,fabsl(-(long double)e.slope*delta/(long double)(U(1)<<(p+f))-slope*(root-v)));
  }
 }
 if(next!=H)return 4;
 std::cout<<"b="<<b<<" k="<<k<<" degree="<<degree<<" p="<<p<<" f="<<f<<" coarse_degree="<<cd<<" rows="<<rows<<" points="<<H-L<<" bad="<<bad<<" collisions="<<coll<<" codec_bad="<<codec_bad<<" decode_bad="<<decode_bad<<" wrap_bad="<<rawbad<<" max_coarse_res="<<maxcoarse<<" max_fine_res="<<(double)maxr/(I(1)<<p)<<" corr=["<<mincorr<<","<<maxcorr<<"] maxdiff="<<maxdiff<<" anchor_err="<<(double)maxanchorerr<<" slope_err="<<(double)maxslopeerr<<" product_err="<<(double)maxprod_err<<" worst="<<(double)worst<<" wx="<<wx<<"\n";
 return bad||coll||codec_bad||decode_bad||rawbad?1:0;
}
