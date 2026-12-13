#define POPULATION
#include "search.cpp"

Vec cross(Vec left,Vec right){
    return {left.y*right.z-left.z*right.y,left.z*right.x-left.x*right.z,left.x*right.y-left.y*right.x};
}
Vec turn(Vec point,Vec axis,double angle){
    return point*cos(angle)+cross(axis,point)*sin(angle)+axis*(axis.dot(point)*(1-cos(angle)));
}
struct State {
    Points points;
    double cost;
};
void mutate(Points &points,double base,double pressure){
    int count=points.size(),index=rng()%count,mode=rng()%10;
    auto stress=[&](int vertex){
        double sum=0;
        for(int other=0;other<count;other++) if(other!=vertex)
            sum+=max(0.,points[vertex].dot(points[other])-1+base*(1+pressure));
        return sum;
    };
    if(mode<5){
        double high=stress(index);
        for(int sample=0;sample<9;sample++){
            int candidate=rng()%count;
            double value=stress(candidate);
            if(value>high){index=candidate;high=value;}
        }
    }
    Vec center=points[index];
    if(mode==0 || mode==5){
        int remove=1+rng()%3;
        while(remove--){
            Vec site{};
            double best=1;
            for(int sample=0;sample<70;sample++){
                Vec probe=mode==0?randomPoint():(center+randomPoint()*(4*sqrt(base))).unit();
                Vec near[3]{};
                double dots[3]={-2,-2,-2};
                for(auto point:points){
                    double dot=point.dot(probe);
                    if(dot<=dots[2]) continue;
                    int slot=2;
                    while(slot && dot>dots[slot-1]){dots[slot]=dots[slot-1];near[slot]=near[slot-1];slot--;}
                    dots[slot]=dot;near[slot]=point;
                }
                Vec normal=cross(near[1]-near[0],near[2]-near[0]).unit();
                if(normal.dot(probe)<0) normal=normal*(-1);
                double closest=-1;
                for(auto point:points) closest=max(closest,point.dot(normal));
                if(closest<best){site=normal;best=closest;}
            }
            points[index]=site;
            index=rng()%count;
        }
    }else if(mode<4 || mode==6){
        vector<int> adjacent;
        for(int other=0;other<count;other++) if(other!=index && center.dot(points[other])>1-1.65*base) adjacent.push_back(other);
        if(adjacent.empty()) return;
        int other=adjacent[rng()%adjacent.size()];
        Vec axis=(center+points[other]).unit();
        double angle=(0.32+uniform()*1.25)*(rng()%2?1:-1);
        points[index]=turn(center,axis,angle);points[other]=turn(points[other],axis,angle);
    }else{
        double radius=base*pow(35.,uniform()),angle=(uniform()-.5)*3.5;
        double scale=sqrt(base)*pow(10.,uniform()*1.6-1.2);
        Vec shift=randomPoint();
        for(auto &point:points) if(point.dot(center)>1-radius){
            if(mode==7) point=turn(point,center,angle);
            else point=(point+(mode==8?shift:randomPoint())*scale).unit();
        }
    }
}
void campaign(int count,int tag,int rounds){
    double record=targetRecord(count);
    double base=1-record,best=1;
    rng.seed(1000000ULL*count+tag);
    string name=to_string(count),path="scratch/"+name+".p"+to_string(tag);
    Points initial(count),grad(count);
    ifstream source("checkpoints/"+name);
    for(auto &point:initial) source>>point.x>>point.y>>point.z;
    if(!source) exit(2);
    for(int cycle=0;cycle<rounds;cycle++){
        double pressure=pow(10.,-2.85+1.55*uniform());
        double target=record-base*pressure;
        vector<State> pool;
        double low=1;
        for(int step=0;step<1200;step++){
            Points trial;
            if(!step && cycle%4==0) trial=initial;
            else if(!step || (step<30 && step%3==0 && cycle%4)){
                int order=1+rng()%8;
                if(count%order>2) order=1;
                trial=seed(count,order,order%2==0 && count%order!=1 && rng()%2,false);
                relax(trial,record-base*(.03+uniform()*.2),210,1e-5);
            }else{
                trial=pool[int(pow(uniform(),1.7)*pool.size())].points;
                mutate(trial,base,pressure);
                if(rng()%4==0) relax(trial,record-base*(.03+uniform()*.11),60,1.e-5);
            }
            relax(trial,target,130,1e-6);
            Energy energy{target,.01,0,0,{},{}};
            double score=sqrt(energy.eval(trial,grad)/count)/base;
            if(pool.size()>=16 && score>pool.back().cost) continue;
            bool duplicate=false;
            for(auto &state:pool) if(abs(score-state.cost)<pressure*.00035){
                if(score<state.cost) state={trial,score};
                duplicate=true;break;
            }
            if(!duplicate) pool.push_back({trial,score});
            sort(pool.begin(),pool.end(),[](auto &left,auto &right){return left.cost<right.cost;});
            if(pool.size()>16) pool.pop_back();
            if(score>=low && (duplicate || step%7)) continue;
            low=min(low,score);
            double limit=record-base*.0004;
            for(int phase=0;phase<8;phase++){
                double gap=relax(trial,limit,phase<2?280:550,1e-10);
                limit+=gap?gap*.98:-base*.0005;
                if(limit>best+base*.00015) break;
            }
            double result=maximum(trial);
            if(result<best){
                best=result;save(path,trial);
                printf("%d %d %d %d %.15f gap %.6g\n",count,tag,cycle,step,best,best-record);fflush(stdout);
            }
        }
        if(cycle%10==0){printf("cycle %d %d %d %.7g\n",count,tag,cycle,low);fflush(stdout);}
    }
}
#ifndef BILLIARDS
int main(int argc,char **argv){
    return streams(argc,argv,campaign);
}
#endif
