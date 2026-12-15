// Exact Mendelian transmission on a finite map. Only population moments are printed.
// Build and replay with src/run.py. A = source indicator, U = within-source residual.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using V=vector<int>;
using D=vector<double>;
using Pair=pair<int,int>;
using Pairs=vector<Pair>;
using Byte=int8_t;
void check(bool ok,const char *why){if(!ok)throw runtime_error(why);}
mt19937_64 rng;
double uniform01(){ return (rng()>>11)*0x1.0p-53; }
normal_distribution<double> normal;
struct Map {
    V start; D pos,k,row;
    double sum=0;
    void build(){
        int L=pos.size();
        k.assign(L,0);row.assign(L,1);
        start.push_back(L);
        for(int i=0;i+1<int(start.size());i++){
            int a=start[i],b=start[i+1];
            for(int j=a+1;j<b;j++){
                check(pos[j]>=pos[j-1],"bad genetic map");
                k[j]=exp(-2*(pos[j]-pos[j-1]));
                row[j]+=row[j-1]*k[j];
            }
            double right=0;
            for(int j=b-2;j>=a;j--){
                right=(right+1)*k[j+1];row[j]+=right;
            }
        }
        sum=accumulate(row.begin(),row.end(),0.);
    }
};
array<Map,3> maps;
int L;
void load(const string &s){
    if(s=="toy"){
        for(auto& m:maps)for(int i=0;i<128;i++){
            if(!(i%32))m.start.push_back(i);
            m.pos.push_back(((i%32)+.5)/32);
        }
    }else{
        ifstream f(s); string h;getline(f,h);
        int chr,bp,last=0;double x,y,z;
        while(f>>chr>>bp>>x>>y>>z){
            if(last!=chr)for(auto& m:maps)m.start.push_back(m.pos.size());
            last=chr;
            maps[0].pos.push_back(x);maps[1].pos.push_back(y);maps[2].pos.push_back(z);
        }
        check(maps[0].start.size()==22,"expected 22 autosomes");
    }
    for(auto& m:maps)m.build();
    L=maps[0].pos.size();
}
struct Gen {
    vector<float> u; vector<Byte> a;
    D x,g,p; V s; // genealogical source, -1 when mixed
    Gen(int n):u(2LL*n*L),a(u.size()),x(n),g(n),p(n),s(n){}
    void trait(int i){
        int ac=0;double uc=0;
        const int j=2*i*L;
        for(int k=j;k<j+2*L;k++){ac+=a[k];uc+=u[k];}
        x[i]=ac/(2.*L);g[i]=(x[i]-.5)+uc/(2*L);
        p[i]=g[i]+sqrt(.5)*normal(rng);
    }
    void founders(int n){
        for(int i=0;i<2*n;i++){
            s[i]=i<n;
            for(int j=2*i*L;j<2*(i+1)*L;j++){
                a[j]=s[i];u[j]=sqrt(double(L))*normal(rng);
            }
            trait(i);
        }
    }
    void gamete(int i,Gen &kids,int out,const Map& m) const {
        // Independent starts and a rate-one Poisson process in Morgans.
        uint64_t bits=rng();
        for(int c=0;c+1<int(m.start.size());c++){
            int h=(bits>>c)&1,a0=m.start[c],b=m.start[c+1],j=a0;
            double v=m.pos[j];
            while(j<b){
                v-=log(1.-uniform01());
                int end=b;
                if(v<=m.pos[b-1])end=lower_bound(m.pos.begin()+j,m.pos.begin()+b,v)-m.pos.begin();
                const int src=(2*i+h)*L+j;
                memcpy(kids.u.data()+out+j,u.data()+src,sizeof(float)*(end-j));
                memcpy(kids.a.data()+out+j,a.data()+src,end-j);
                j=end;h^=1;
            }
        }
    }
};
double variance(const D&v,const V& ids){
    double s=0,q=0;
    for(int i:ids){s+=v[i];q+=v[i]*v[i];}
    return max(1.e-14,(q-s*s/ids.size())/ids.size());
}
// No mating between siblings. In the common pool siblings are kept on one side.
// For the separate pools reject any starting pair or proposed swap joining siblings.
void match(V ids,const Gen &w,double wx,double wy,bool common,Pairs &pairs){
    if(ids.empty())return;
    check(ids.size()%2==0&&ids.size()>=4,"pool too small");
    int m=ids.size()/2;
    if(common){
        V order(m);iota(order.begin(),order.end(),0);shuffle(order.begin(),order.end(),rng);
        for(int i=0;i<m;i++){ids[2*i]=2*order[i];ids[2*i+1]=2*order[i]+1;}
        shuffle(ids.begin()+m,ids.end(),rng);
    }else{
        bool ok=false;
        while(!ok){
            ok=true;shuffle(ids.begin(),ids.end(),rng);
            for(int i=0;i<m;i++)if(ids[i]/2==ids[i+m]/2){ok=false;break;}
        }
    }
    if(wx||wy){
        double ax=wx/variance(w.x,ids),ay=wy/variance(w.p,ids);
        V v(m);iota(v.begin(),v.end(),0);
        for(int loop=0;loop<6;loop++){
            shuffle(v.begin(),v.end(),rng);
            for(int h=0;h+1<m;h+=2){
                int i=v[h],j=v[h+1],a=ids[i],b=ids[j],c=ids[i+m],d=ids[j+m];
                if(a/2==d/2||b/2==c/2)continue;
                double delta=ax*(w.x[a]-w.x[b])*(w.x[c]-w.x[d])+ay*(w.p[a]-w.p[b])*(w.p[c]-w.p[d]);
                if(uniform01()<1/(1+exp(delta)))swap(ids[m+i],ids[m+j]);
            }
        }
    }
    for(int i=0;i<m;i++)pairs.emplace_back(ids[i],ids[i+m]);
}
struct KStats{
    double info=0,local_den=0,local_num=0,den=0,num=0,num2=0,sum_plus=0,k_sum=0;
    double sum_A=0, sum_Au=0,sum_u=0;
    void add(const Gen &w,int i,const Map &m){
        const auto a=w.a.data()+2*i*L;
        const auto u=w.u.data()+2*i*L;
        k_sum+=m.sum;
        sum_A+=2*L*w.x[i];
        double tot=2*L*(w.g[i]-w.x[i]+.5);sum_u+=tot;
        if(w.s[i]!=-1){
            sum_Au+=w.s[i]*tot;
            double sign=2*w.s[i]-1,dot=0;
            for(int j=0;j<L;j++)dot+=m.row[j]*(double(u[j])+u[j+L]);
            sum_plus+=sign*dot;
            return;
        }
        double pa=0,pu=0,pa2=0,pu2=0,sa=0,su=0,l=0,n=0,d=0,z=0,z2=0,q=0,au=0;
        for(int j=0;j<L;j++){
            double aa=a[j]-a[j+L],uu=double(u[j])-u[j+L];
            double as=a[j]+a[j+L]-1,us=double(u[j])+u[j+L];
            const double k=m.k[j],k2=k*k;
            pa*=k;pu*=k;pa2*=k2;pu2*=k2;sa*=k;su*=k;
            l+=aa*aa;n+=aa*uu;
            d+=aa*(aa+2*pa);z+=aa*(uu+pu)+pa*uu;
            z2+=aa*(uu+pu2)+pa2*uu;
            q+=as*(us+su)+sa*us;
            au+=a[j]*double(u[j])+a[j+L]*double(u[j+L]);
            pa+=aa;pu+=uu;pa2+=aa;pu2+=uu;sa+=as;su+=us;
        }
        sum_plus+=q;den+=d;num+=z;num2+=z2;local_den+=l;local_num+=n;info+=(l>0);sum_Au+=au;
    }
    void print(int N){
        double tag=1+sum_Au/sum_A-(sum_u-sum_Au)/(2.*N*L-sum_A);
        double b=den>0?1+num/den:NAN,local=local_den>0?1+local_num/local_den:NAN;
        // Scaling by total kernel mass, C = same copy and T = opposite copy.
        cout<<'\t'<<info/N<<'\t'<<tag<<'\t'<<local<<'\t'<<b<<'\t'<<b-local
            <<'\t'<<(sum_plus+num)/(4*k_sum)<<'\t'<<(sum_plus-num)/(4*k_sum)
            <<'\t'<<den/(2*k_sum)<<'\t'<<(num2-num)/(4*k_sum)
            <<'\t'<<den/(16.*N*L*L)<<'\t'<<local_den/(N*double(L));
    }
};
struct Means{
    int n=0;double g=0,p=0;
    void add(const Gen&w,int i){n++;g+=w.g[i];p+=w.p[i];}
    void print(){cout<<'\t'<<(n?g/n:NAN)<<'\t'<<(n?p/n:NAN);}
};
int main(int argc,char**argv){
    check(argc==7,"forward MAP MODE N_PER_SOURCE SEED SEXMAP(0/1) MAX_ACCEPT");
    string mode=argv[2];int n=stoi(argv[3]);uint64_t seed=stoull(argv[4]);bool sex=stoi(argv[5]);
    double rate=stod(argv[6]);check(n>=500&&n%2==0&&rate>=0&&rate<=1,"invalid settings");
    bool common=(mode=="common"||mode=="pulse");
    bool back=mode=="back", bridge=mode=="bridge";
    check(common||bridge||back||mode=="rare"||mode=="entry"||mode=="neutral"||mode=="random","unknown mode");
    rng.seed(seed);load(argv[1]);
    Gen w(2*n),kids(2*n); w.founders(n);
    cout<<setprecision(12)<<"adult\tsource_fraction\tA_G\tA_P\tB_G\tB_P\tentry_rate\tcross_G\tcross_P\tstay_G\tstay_P\tinfo\ttag\tlocal\tbeta\twedge\tC\tT\tD\tdC\tgam_var\tdiscord\tsib_g\tsib_p\tsib_ss\tnewshare\tnew_beta\told_beta";
    if(back)cout<<"\tback_rate\tback_G\tback_P";
    cout<<'\n';
    V all(2*n);iota(all.begin(),all.end(),0);
    vector<char> fresh(2*n,0),next(2*n,0);
    if(common){
        // Random founder labels, preserving the balanced counts.
        shuffle(w.s.begin(),w.s.end(),rng);
        for(int i:all){
            fill(w.a.begin()+2*i*L,w.a.begin()+2*(i+1)*L,w.s[i]);w.trait(i);
        }
    }
    for(int t=0;t<=20;t++){
        V A,B,M; Means ma,mb;
        for(int i:all){
            if(w.s[i]==1){A.push_back(i);ma.add(w,i);}
            else if(w.s[i]==0){B.push_back(i);mb.add(w,i);}
            else M.push_back(i);
        }
        cout<<t<<'\t'<<(A.size()+B.size())/(2.*n);ma.print();mb.print();
        if(t==20){for(int j=0;j<22+3*back;j++)cout<<"\tnan";cout<<'\n';break;}
        Pairs pairs;
        double bg=0,bp=0;int bn=0;
        if(common||(bridge&&t>0)){
            bool assort=bridge||mode=="common"||!t;
            match(all,w,assort?.9:0,assort?.8:0,true,pairs);
        }else{
            check(A.size()==B.size(),"unequal reservoirs");
            shuffle(A.begin(),A.end(),rng);shuffle(B.begin(),B.end(),rng);
            V stayA,stayB;
            for(int k=0;k<int(A.size());k++){
                int a=A[k],b=B[k];double dy=w.p[a]-w.p[b];
                double pr=(mode=="neutral"||mode=="random")?rate:rate*exp(-.5*dy*dy);
                if(uniform01()<pr)pairs.emplace_back(a,b);
                else{stayA.push_back(a);stayB.push_back(b);}
            }
            if(pairs.size()%2){
                swap(pairs[rng()%pairs.size()],pairs.back());
                stayA.push_back(pairs.back().first);stayB.push_back(pairs.back().second);pairs.pop_back();
            }
            if(back&&!M.empty()){
                // One random proposal to a source partner per mixed adult where feasible.
                shuffle(M.begin(),M.end(),rng);shuffle(stayA.begin(),stayA.end(),rng);
                shuffle(stayB.begin(),stayB.end(),rng);
                int ntry=min(M.size()/2,stayA.size());
                array<V,2> hits;
                for(int h=0;h<2;h++)for(int j=0;j<ntry;j++){
                    int x=h?stayB[j]:stayA[j],y=M[2*j+h];
                    double dy=w.p[x]-w.p[y];
                    if(uniform01()<.15*exp(-.5*dy*dy))hits[h].push_back(j);
                }
                bn=min(hits[0].size(),hits[1].size());bn-=bn%2;
                V used(2*n,0);
                for(int h=0;h<2;h++){
                    shuffle(hits[h].begin(),hits[h].end(),rng);
                    for(int j=0;j<bn;j++){
                        int k=hits[h][j],x=h?stayB[k]:stayA[k],y=M[2*k+h];
                        pairs.emplace_back(x,y);
                        used[x]=used[y]=1;
                        bg+=(h?-1:1)*w.g[x];bp+=(h?-1:1)*w.p[x];
                    }
                }
                for(auto pool:{&stayA,&stayB,&M})
                    pool->erase(remove_if(pool->begin(),pool->end(),[&](int i){return used[i];}),pool->end());
            }
            bool assort=bridge||back||mode=="rare"||mode=="neutral";
            match(stayA,w,0,assort?.8:0,false,pairs);match(stayB,w,0,assort?.8:0,false,pairs);
            match(M,w,assort?.9:0,assort?.8:0,false,pairs);
        }
        check(int(pairs.size())==n,"pair count");
        double cg=0,cp=0;int nc=0,na=0,nb=0;
        double ga=0,gb=0,pa=0,pb=0;
        KStats ks;
        double newden=0,newnum=0;
        for(int k=0;k<n;k++){
            auto [a,b]=pairs[k];
            if((rng()&1))swap(a,b);
            int s=(w.s[a]==w.s[b])?w.s[a]:-1;
            bool cross=w.s[a]>=0&&w.s[b]>=0&&s==-1;
            if(cross){
                nc++;double sign=w.s[a]-w.s[b];
                cg+=sign*(w.g[a]-w.g[b]);cp+=sign*(w.p[a]-w.p[b]);
            }
            if(s==1){na+=2;ga+=w.g[a]+w.g[b];pa+=w.p[a]+w.p[b];}
            if(s==0){nb+=2;gb+=w.g[a]+w.g[b];pb+=w.p[a]+w.p[b];}
            for(int h=0;h<2;h++){
                int i=h?b:a;
                const auto &map=maps[sex?h+1:0];
                double old=ks.den,u=ks.num;
                ks.add(w,i,map);
                if(fresh[i]){newden+=ks.den-old;newnum+=ks.num-u;}
                for(int c=2*k;c<=2*k+1;c++)w.gamete(i,kids,(2*c+h)*L,map);
            }
            for(int c=2*k;c<=2*k+1;c++){kids.s[c]=s;next[c]=cross;kids.trait(c);}
        }
        cout<<'\t'<<((common||(bridge&&t>0))?nc/double(n):nc/double(A.size()))<<'\t'<<(nc?cg/nc:NAN)<<'\t'<<(nc?cp/nc:NAN)
            <<'\t'<<(na&&nb?ga/na-gb/nb:NAN)<<'\t'<<(na&&nb?pa/na-pb/nb:NAN);
        ks.print(2*n);
        double xx=0,xg=0,xp=0;
        for(int i=0;i<2*n;i+=2){
            double dx=kids.x[i]-kids.x[i+1];
            xx+=dx*dx;xg+=dx*(kids.g[i]-kids.g[i+1]);xp+=dx*(kids.p[i]-kids.p[i+1]);
        }
        check(t||xx==0,"F1 cannot vary");
        cout<<'\t'<<(xx?xg/xx:NAN)<<'\t'<<(xx?xp/xx:NAN)<<'\t'<<xx<<'\t'<<(ks.den?newden/ks.den:NAN)
            <<'\t'<<(newden?1+newnum/newden:NAN)<<'\t'<<(ks.den-newden>1e-6?1+(ks.num-newnum)/(ks.den-newden):NAN);
        if(back)cout<<'\t'<<bn/double(A.size())<<'\t'<<(bn?bg/bn:0)<<'\t'<<(bn?bp/bn:0);
        cout<<'\n';
        swap(w,kids);swap(fresh,next);
    }
    return 0;
}
