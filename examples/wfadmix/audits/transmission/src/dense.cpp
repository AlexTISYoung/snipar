#define main simulator_entry
#include "forward.cpp"
#undef main

void close_check(double x, double y) {
    if(abs(x-y) > 1e-9*max({1.,abs(x),abs(y)})){
        cerr<<setprecision(15)<<x<<" != "<<y<<endl;
        abort();
    }
}

void verify_map(const string &name) {
    for(auto &m : maps)m=Map{};
    load(name);
    const int N=12;
    Gen parents(N);
    for(int i=0;i<N;++i){
        parents.s[i]=i<4?i%2:-1;
        for(int h=0;h<2;h++)for(int j=0;j<L;++j){
            int k=(2*i+h)*L+j;
            parents.a[k]=i<6?i%2:int(uniform01()<.55);
            parents.u[k]=sqrt(L)*normal(rng);
        }
        parents.trait(i);
    }
    for(const auto& m:maps){
        KStats stats;
        double c=0,t=0,next=0,d=0,dl=0,nl=0,mass=0,sa=0,sau=0,su=0;
        for(int i=0;i<N;++i){
            stats.add(parents,i,m);
            auto a=parents.a.data()+2*i*L;
            auto u=parents.u.data()+2*i*L;
            for(int j=0;j<L;++j){
                double rowsum=0;
                dl+=pow(a[j]-a[j+L],2);
                nl+=(a[j]-a[j+L])*(double(u[j])-u[j+L]);
                sa+=a[j]+a[j+L];sau+=a[j]*double(u[j])+a[j+L]*double(u[j+L]);
                su+=double(u[j])+u[j+L];
                auto it=upper_bound(m.start.begin(),m.start.end(),j);
                for(int k=*(it-1); k<*it; ++k){
                    double w=exp(-2*abs(m.pos[j]-m.pos[k])),r=(1-w)/2;
                    auto cis=((a[j]-.5)*u[k]+(a[j+L]-.5)*u[k+L])/2;
                    auto trans=((a[j]-.5)*u[k+L]+(a[j+L]-.5)*u[k])/2;
                    c+=w*cis;t+=w*trans;
                    d+=w*(a[j]-a[j+L])*(a[k]-a[k+L]);
                    next+=w*((1-r)*cis+r*trans);
                    rowsum+=w;
                }
                mass+=rowsum;
                close_check(rowsum,m.row[j]);
            }
        }
        close_check(stats.sum_A,sa);
        close_check(stats.sum_Au,sau);
        close_check(stats.sum_u,su);
        close_check(stats.k_sum,mass);
        close_check((stats.sum_plus+stats.num)/4,c);
        close_check((stats.sum_plus-stats.num)/4,t);
        close_check(stats.den,d);
        close_check(stats.local_den,dl);
        close_check(stats.local_num,nl);
        close_check((stats.num2-stats.num)/4,(next-c));
    }
    cout<<name<<" OK N="<<N<<" L="<<L<<endl;
}

void verify_meiosis(){
    const auto &m=maps[0];
    Gen parent(1),kid(1);
    parent.s[0]=-1;
    for(int j=0;j<L;j++){
        parent.a[j]=((j%32)<22);
        parent.a[j+L]=(j%32>25);
        parent.u[j]=(j%32==0)?0.:1.2;
        parent.u[j+L]=-1.6;
    }
    parent.trait(0);
    KStats s;
    s.add(parent,0,m);
    const int n=25000;
    double x2=0,x4=0,xu=0,xu2=0;
    for(int t=0;t<n;++t){
        parent.gamete(0,kid,0,m);
        double x=-parent.x[0]/2,u=-(parent.g[0]-parent.x[0]+.5)/2;
        for(int j=0;j<L;j++){
            x+=.5*kid.a[j]/L;
            u+=.5*kid.u[j]/L;
        }
        x2+=x*x;x4+=x*x*x*x;xu+=x*u;xu2+=x*x*u*u;
    }
    double z1=(x2/n-s.den/(16.*L*L))/sqrt((x4/n-pow(x2/n,2))/n);
    double z2=(xu/n-s.num/(16.*L*L))/sqrt((xu2/n-pow(xu/n,2))/n);
    cout<<"Gametes, variance and covariance differences in empirical MCSE: "<<z1<<", "<<z2<<endl;
    check(abs(z1)<5 && abs(z2)<5,"meiosis");
}
int main(){
    rng.seed(223);
    verify_map("toy");
    verify_meiosis();
    for(auto table:{"coarse","human","fine"})
        verify_map(string("map/")+table+".tsv");
}
