#define MODES
#define POPULATION
#include "search.cpp"

void scan(int count,int tag,int rounds){
    string name=to_string(count);
    ifstream input("scratch/modes-"+name);
    Points initial(count);
    for(auto &point:initial) input>>point.x>>point.y>>point.z;
    vector<Points> fields;
    while(input){
        Points field(count);
        for(auto &point:field) input>>point.x>>point.y>>point.z;
        if(input) fields.push_back(field);
    }
    if(fields.size()<32) exit(2);
    double record=maximum(initial),base=1-record,best=1;
    for(int round=0;round<rounds;round++){
        rng.seed(100000000ULL*count+1000000ULL*tag+round);
        direction=fields[round%fields.size()];
        if(round>=int(fields.size()) && rng()%2){
            direction.assign(count,Vec{});
            int number=2+rng()%31;
            for(int index=0;index<number;index++) add(direction,fields[index],(uniform()-.5)/sqrt(index+1));
            double scale=1/sqrt(inner(direction,direction));
            for(auto &point:direction) point=point*scale;
        }
        double largest=0;
        for(auto point:direction) largest=max(largest,sqrt(point.dot(point)));
        double scale=pow(10.,-2.4+2.65*uniform());
        displacement=scale*sqrt(base)/largest;
        if(rng()%2) displacement=-displacement;
        Points trial=initial;
        add(trial,direction,displacement);
        for(auto &point:trial) point=point.unit();
        stiffness=base*.4;
        double pressure=base*pow(10.,-5+3.5*uniform());
        relax(trial,record-pressure,200,1.e-7);
        stiffness=0;
        double limit=record-base*.00005;
        for(int phase=0;phase<8;phase++){
            double gap=relax(trial,limit,phase<2?350:700,1.e-10);
            limit+=gap?gap*.98:-base*.00015;
            if(limit>min(best,record)+base*.000025) break;
            if(phase==1 && limit>record-base*.000002) break;
        }
        double peak=maximum(trial);
        if(peak<best){
            best=peak;save("scratch/"+name+".m"+to_string(tag),trial);
            printf("%d %d %d %.15f %.7g\n",count,tag,round,best,best-record);fflush(stdout);
        }
    }
}
int main(int argc,char **argv){
    return streams(argc,argv,scan,true);
}
