#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <gmp.h>
#include <numeric>
#include <vector>
#include <map>
using namespace std;using U=uint64_t;using I=long long; 
int inv(U x,int p){int a=x%p,b=p,c=1,d=0;while(b){int q=a/b,z=a-q*b;a=b;b=z;z=c-q*d;c=d;d=z;}return (c%p+p)%p;}
struct Site{int a,b;bool good(int x,int p)const{int t=(x+a)%p;return (t*t+b*b)%p!=0;}};
vector<Site> base;vector<int> masks;
struct P{int p,inv;vector<U>words;};
struct S{U r;int targets;};
static int count(int n){return __builtin_popcount(n);}
bool isp(U x,Site s,mpz_t z){mpz_set_ui(z,x+s.a);if(s.b){mpz_mul(z,z,z);mpz_add_ui(z,z,s.b*s.b);}return mpz_probab_prime_p(z,12)!=0;}
int main(int argc,char**argv){int end=atoi(argv[1]),cut=atoi(argv[2]),B=atoi(argv[3]),L=atoi(argv[4]),mode=atoi(argv[5]);int N=L/64;
 setvbuf(stdout,NULL,_IOLBF,0);
 vector<pair<int,int>> z = mode==0?vector<pair<int,int>>{{0,0},{-1,1},{0,2},{1,3},{2,4},{3,3},{4,4},{5,5},{4,6},{5,7},{-2,2},{3,7},{6,8},{7,9}}:
 vector<pair<int,int>>{{0,0},{-1,1},{-2,2},{-3,1},{-4,2},{-5,3},{-6,4},{0,2},{1,3},{2,4},{-5,5},{3,3},{1,5}};
 for(auto[a,b]:z)base.push_back({-a,b}); // mirror across imaginary axis 
 int cm=(1<<10)-1;
 if(mode==0)for(int t:{3,5,6,12})masks.push_back(cm|(t<<10));else for(int t:{3,5,6})masks.push_back(cm|(t<<10));
 int all=(1<<masks.size())-1; vector<int>primes;for(int p=3;p<=B;p+=2){bool prime=true;for(int q:primes){if(q*q>p)break;if(p%q==0){prime=false;break;}}if(prime)primes.push_back(p);}
 U M=4;vector<S>res={{3,all}};for(int p:primes){if(!(p==3||p==7||(p%4==1&&p<=cut)))continue;int invM=inv(M,p);vector<S> nr;
 vector<int>rM(p);for(int x=0;x<p;x++){int d=0;for(int j=0;j<base.size();j++)if(!base[j].good(x,p))d|=1<<j;int m=0;for(int j=0;j<masks.size();j++)if(!(masks[j]&d))m|=1<<j;rM[x]=m;}
 for(auto [r,m]:res){int rem=r%p;for(int x=0;x<p;x++){int t=rM[x]&m;if(count(t)<2)continue;nr.push_back({r+M*((x+p-rem)*invM%p),t});}}M*=p;res.swap(nr);}
 // Explore all high-multiplicity residues first. Lower-multiplicity candidates remain searchable if time permits.
 sort(res.begin(),res.end(),[](S a,S b){int x=count(a.targets),y=count(b.targets);return x!=y?x>y:a.r<b.r;});
 printf("M %llu res %zu, L %d B %d\n",(unsigned long long)M,res.size(),L,B);
 map<int,int> groups;for(auto&r:res)groups[r.targets]++;for(auto[m,k]:groups)printf("group %d %d\n",m,k);
 struct Group{vector<int> req,extra;vector<P>tab;};
 map<int,Group> gr;
 for(auto[ti,nr]:groups){Group g;int required=(1u<<base.size())-1,un=0;for(int i=0;i<masks.size();i++)if(ti>>i&1){required&=masks[i];un|=masks[i];}
 for(int i=0;i<base.size();i++)if(required>>i&1)g.req.push_back(i);else if(un>>i&1)g.extra.push_back(i);
 for(int p:primes){if(M%p==0 || (p%4!=1 && p>13)) continue;
 int n0=0;vector<char>gp(p,1);for(int j:g.req)for(int k=0;k<p;k++)if(!base[j].good(k,p))gp[k]=0;
 vector<U>tbl(p+N);int s=64*(M%p)%p;int st=0;for(int j=0;j<p;j++){
   U word=0;int a=st;for(int k=0;k<64;k++){if(gp[a])word|=U(1)<<k;a+=M%p;if(a>=p)a-=p;}
   tbl[j]=word;st+=s;if(st>=p)st-=p;}
 for(int j=p;j<p+N;j++)tbl[j]=tbl[j-p];
 g.tab.push_back({p,inv(s,p),move(tbl)});}
 gr[ti]=move(g);}
 mpz_t zz;mpz_init(zz);vector<U>word(N);U slots=0,gmpCalls=0,hits=0,core=0;
 auto start=chrono::steady_clock::now();for(U t=0;;t++){if((t&511)==0&&time(0)>=end)break;
 S cur=res[t%res.size()];U r=cur.r+(t/res.size())*M*L;auto&g=gr.at(cur.targets);fill(word.begin(),word.end(),~U(0));
 for(auto&p:g.tab){int b=(r%p.p)*p.inv%p.p;const auto* src=p.words.data()+b;for(int j=0;j<N;j++)word[j]&=src[j];}
 for(int j=0;j<N;j++)for(U bits=word[j];bits;bits&=bits-1){int b=__builtin_ctzll(bits);U x=r+M*(64*j+b);bool ok=true;
 for(int k:g.req){gmpCalls++;if(!isp(x,base[k],zz)){ok=false;break;}}if(!ok)continue;
 core++;int alive=cur.targets;for(int k:g.extra){gmpCalls++;if(!isp(x,base[k],zz)){for(int l=0;l<masks.size();l++)if(masks[l]>>k&1)alive&=~(1<<l);}if(!alive)break;}
 if(alive){hits++;printf("HIT x=%llu mask=%d mode=%d sites=23 slots=%llu\n",(unsigned long long)x,alive,mode,(unsigned long long)slots);}}
 slots+=L;if((t&65535)==0)printf("slots %llu core %llu hits %llu tests %llu sec %.2f\n",(unsigned long long)slots,(unsigned long long)core,(unsigned long long)hits,(unsigned long long)gmpCalls,chrono::duration<double>(chrono::steady_clock::now()-start).count());}
 printf("DONE slots %llu core %llu hits %llu tests %llu\n",(unsigned long long)slots,(unsigned long long)core,(unsigned long long)hits,(unsigned long long)gmpCalls);}
