#define POPULATION
#include "search.cpp"

constexpr double tau=6.283185307179586;
struct Family {int order,kind,mask;};
void configure(Family family){
    auto [order,kind,mask]=family;
    fixedSites.clear();groupOps.clear();
    if(kind>=4){
        for(int perm=0;perm<3;perm++) for(int flip:{1,-1}) for(int quarter=0;quarter<4;quarter++){
            if(kind==4 && quarter%2) continue;
            groupOps.push_back({cos(quarter*tau/4),sin(quarter*tau/4),double(flip),double(flip),perm});
        }
        for(int first=-1;first<=1;first++) for(int second=-1;second<=1;second++) for(int third=-1;third<=1;third++){
            Vec site{double(first),double(second),double(third)};
            int norm=int(site.dot(site));
            if(!norm) continue;
            int flag=norm==1?1:norm==2?2:first*second*third>0?4:8;
            if(mask&flag) fixedSites.push_back(site.unit());
        }
        return;
    }
    for(int copy=0;copy<(kind?2:1)*order;copy++){
        double angle=tau*(copy+(copy>=order && kind==2?.5:0))/order;
        groupOps.push_back({cos(angle),sin(angle),copy>=order && kind==1?-1.:1.,copy>=order?-1.:1.});
    }
    if(mask&1) fixedSites.push_back({0,0,1});
    if(mask&2) fixedSites.push_back({0,0,-1});
    for(int ring=0;ring<2;ring++) if(mask&(4<<ring)) for(int site=0;site<order;site++)
        fixedSites.push_back(sphere(0,tau*(site+ring*.5)/order));
}
void explore(int count,int tag,int rounds){
    double record=targetRecord(count);
    double base=1-record,best=1;
    vector<Family> families;
    auto consider=[&](Family family){
        configure(family);
        if((count-fixedSites.size())%groupOps.size() || maximum(fixedSites)>record) return;
        families.push_back(family);
    };
    for(int kind:{4,5}) for(int mask=0;mask<16;mask++){
        if(kind==5 && bool(mask&4)!=bool(mask&8)) continue;
        if(kind==4 && (mask&2)) continue;
        consider({0,kind,mask});
    }
    for(int order=1;order<=9;order++) for(int kind=0;kind<=3;kind++) for(int mask:{0,1,3,4,7,12,15}){
        if(order==1 && kind!=2) continue;
        if(kind && (mask&3)==1) continue;
        if(kind!=1 && mask>=4) continue;
        consider({order,kind,mask});
    }
    vector<double> minima(families.size(),1);
    for(int round=0;round<rounds;round++){
        rng.seed(100000000ULL*count+1000000ULL*tag+round);
        int index=round%families.size();
        Family family=families[index];
        configure(family);
        int size=(count-fixedSites.size())/groupOps.size();
        Points current(size),grad(size);
        for(auto &point:current) point=randomPoint();
        relax(current,record-base*(.02+.23*uniform()),230,1e-6);
        double pressure=base*pow(10.,-3+uniform()*1.6),cost=1,low=1;
        Points leader=current;
        int hops=round/int(families.size())%3==0?1:55;
        for(int hop=0;hop<hops;hop++){
            Points trial=hop%12==0?leader:current;
            if(hop){
                int vertex=rng()%size;
                if(rng()%3==0) trial[vertex]=randomPoint();
                else{
                    Vec center=trial[vertex];
                    double radius=base*(.8+uniform()*11),scale=sqrt(base)*(.3+uniform());
                    for(auto &point:trial){
                        double closest=-1;
                        for(auto op:groupOps) closest=max(closest,center.dot(op.apply(point)));
                        if(closest>1-radius) point=(point+randomPoint()*scale).unit();
                    }
                }
            }
            relax(trial,record-pressure,140,1e-6);
            Energy energy{record-pressure,.02,0,0,{},{}};
            double score=sqrt(energy.eval(trial,grad)/size);
            if(score<low){low=score;leader=trial;}
            if(score<cost-base*.001*pow(.02,double(hop)/hops)*log(uniform())){current=trial;cost=score;}
        }
        double limit=record-base*.00015;
        for(int phase=0;phase<6;phase++){
            double gap=relax(leader,limit,phase<2?240:440,1e-9);
            limit+=gap?gap*.98:-base*.0005;
            if(limit>minima[index]+base*.00015) break;
        }
        Points full=fixedSites;
        for(auto point:leader) for(auto op:groupOps) full.push_back(op.apply(point));
        fixedSites.clear();groupOps.clear();
        double peak=maximum(full);
        if(peak>=minima[index]) continue;
        minima[index]=peak;
        printf("family %d %d %d %d %d %d %.15f %.6g\n",count,tag,round,family.order,family.kind,family.mask,peak,peak-record);fflush(stdout);
        for(int release=0;release<5;release++){
            Points trial=full;
            double scale=sqrt(base)*pow(10.,-3+.65*release);
            for(auto &point:trial) point=(point+randomPoint()*scale).unit();
            limit=peak-base*pow(10.,-4+.55*release);
            for(int phase=0;phase<9;phase++){
                double gap=relax(trial,limit,phase<2?350:700,1e-10);
                limit+=gap?gap*.98:-base*.0005;
                if(limit>best+base*.0003) break;
            }
            double result=maximum(trial);
            if(result<best){
                best=result;save("scratch/"+to_string(count)+".o"+to_string(tag),trial);
                printf("best %d %d %d %d %.15f %.6g\n",count,tag,round,release,best,best-record);fflush(stdout);
            }
        }
    }
}
int main(int argc,char **argv){
    return streams(argc,argv,explore);
}
