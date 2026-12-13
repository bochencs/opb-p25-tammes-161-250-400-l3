#define BILLIARDS
#include "population.cpp"

struct Flip {
    int index;
    Vec shift;
    double size;
};
void flipSearch(int count,int tag,int rounds){
    string name=to_string(count);
    ifstream source("scratch/modes-"+name);
    Points initial(count);
    for(auto &point:initial) source>>point.x>>point.y>>point.z;
    if(!source) exit(2);
    double record=maximum(initial),base=1-record;
    vector<Flip> flips;
    for(int index=0;index<count;index++){
        Vec center=initial[index];
        vector<Vec> near;
        for(int other=0;other<count;other++) if(index!=other && initial[other].dot(center)>record-base*.06) near.push_back(initial[other]);
        for(int first=0;first<int(near.size());first++) for(int second=0;second<first;second++){
            Vec normal=cross(near[first],near[second]).unit();
            double height=center.dot(normal);
            if(abs(height)>sqrt(base)*.35 || abs(height)<1e-8) continue;
            flips.push_back({index,normal*(-2*height),abs(height)});
        }
    }
    sort(flips.begin(),flips.end(),[](auto left,auto right){return left.size<right.size;});
    if(flips.empty()) return;
    Points leader=initial;
    double best=1;
    for(int round=0;round<rounds;round++){
        rng.seed(count*100000000ULL+tag*1000000ULL+round);
        Points trial=round%3?initial:leader;
        int number=round<int(flips.size())?1:2+rng()%8;
        Vec center=initial[flips[round%flips.size()].index];
        double radius=base*pow(2/base,uniform());
        for(int step=0;step<number;step++){
            auto change=flips[round%flips.size()];
            if(step) for(int attempt=0;attempt<30;attempt++){
                change=flips[int(pow(uniform(),1.8)*flips.size())];
                if(initial[change.index].dot(center)>1-radius) break;
            }
            auto &point=trial[change.index];
            point=(point+change.shift*(.55+uniform()*1.35)).unit();
        }
        double limit=record-base*pow(10.,-6.7+uniform()*3.4);
        relax(trial,limit,260,1e-9);
        limit=record-base*.000002;
        for(int phase=0;phase<5;phase++){
            double gap=relax(trial,limit,phase==0?370:750,1e-11);
            if(!gap) break;
            limit+=gap*.97;
            if(limit>record+base*.000001 || (phase==1 && limit>record-base*.0000001)) break;
        }
        double result=maximum(trial);
        if(result<best){
            best=result;leader=trial;save("scratch/"+name+".f"+to_string(tag),trial);
            printf("%d %d %d %.15f %.6g\n",count,tag,round,best,best-record);fflush(stdout);
        }
    }
}
int main(int argc,char **argv){
    return streams(argc,argv,flipSearch,true);
}
