#define BILLIARDS
#include "population.cpp"

struct Frame {
    Vec normal,first,second;
    Frame(Vec center,Vec direction):normal(center),first(cross(center,direction).unit()),second(cross(center,first)){}
    Vec transfer(Vec point,const Frame &dest,double sign) const {
        return dest.normal*normal.dot(point)+dest.first*first.dot(point)+dest.second*(sign*second.dot(point));
    }
};
int anchor(const Points &points,double base){
    int count=points.size(),best=rng()%count;
    double high=-1;
    int samples=rng()%3?1:30;
    for(int sample=0;sample<samples;sample++){
        int index=rng()%count;
        double weight=uniform();
        for(auto point:points){
            double gap=(1-points[index].dot(point))/base;
            if(gap>1.20 && gap<2.10) weight++;
        }
        if(weight>high){high=weight;best=index;}
    }
    return best;
}
Vec towards(const Points &points,int index,double base){
    vector<int> near;
    for(int other=0;other<int(points.size());other++) if(other!=index && points[index].dot(points[other])>1-1.5*base) near.push_back(other);
    return near.empty()?randomPoint():points[near[rng()%near.size()]];
}
void splice(Points &trial,const Points &donor,double base){
    int dest=anchor(trial,base),src=anchor(donor,base);
    Frame target(trial[dest],towards(trial,dest,base)),origin(donor[src],towards(donor,src,base));
    int size=5+int(pow(uniform(),1.6)*trial.size()*.56);
    vector<pair<double,int>> left,right;
    for(int index=0;index<int(trial.size());index++){
        left.emplace_back(-target.normal.dot(trial[index]),index);
        right.emplace_back(-origin.normal.dot(donor[index]),index);
    }
    nth_element(left.begin(),left.begin()+size,left.end());
    nth_element(right.begin(),right.begin()+size,right.end());
    double sign=rng()%2?1:-1;
    for(int index=0;index<size;index++) trial[left[index].second]=origin.transfer(donor[right[index].second],target,sign);
}
struct Member {
    Points points;
    double cost;
    array<double,12> signature;
};
array<double,12> fingerprint(const Points &points,double base){
    array<double,12> result{};
    for(int first=0;first<int(points.size());first++) for(int second=0;second<first;second++){
        double gap=(1-points[first].dot(points[second]))/base;
        if(gap>=3.4) continue;
        double slot=max(0.,(gap-1)*5);
        int bin=int(slot);
        if(bin<12) result[bin]+=bin+1-slot;
        if(bin<11) result[bin+1]+=slot-bin;
    }
    return result;
}
void breed(int count,int tag,int rounds){
    double record=targetRecord(count);
    double base=1-record,best=1;
    Points initial(count),grad(count);
    ifstream source("checkpoints/"+to_string(count));
    for(auto &point:initial) source>>point.x>>point.y>>point.z;
    if(!source) exit(2);
    for(int cycle=0;cycle<rounds;cycle++){
        rng.seed(count*100000000ULL+tag*1000000ULL+cycle);
        double pressure=pow(10.,-2.8+1.37*uniform());
        double target=record-base*pressure;
        vector<Member> pool;
        double tolerance=3+uniform()*28;
        for(int step=0;step<2500;step++){
            Points trial;
            if(step==0 && cycle%2==0) trial=initial;
            else if(step<48 || rng()%50==0){
                trial=seed(count,1,false,false);
                relax(trial,record-base*(.01+.23*uniform()),190,1e-5);
            }else{
                auto pick=[&](){return int(pow(uniform(),2)*pool.size());};
                trial=pool[pick()].points;
                if(rng()%3) splice(trial,pool[pick()].points,base);
                else mutate(trial,base,pressure);
                if(rng()%3==0) relax(trial,record-base*(.02+uniform()*.10),75,1e-5);
            }
            relax(trial,target,165,1e-6);
            Energy energy{target,.02,0,0,{},{}};
            double cost=sqrt(energy.eval(trial,grad)/count)/base;
            if(pool.size()>=24 && cost>=pool.back().cost) continue;
            auto signature=fingerprint(trial,base);
            int match=-1;
            double distance=tolerance;
            for(int index=0;index<int(pool.size());index++){
                double diff=0;
                for(int bin=0;bin<12;bin++) diff+=pow(pool[index].signature[bin]-signature[bin],2);
                if(diff<distance){distance=diff;match=index;}
            }
            if(match>=0){
                if(cost>=pool[match].cost) continue;
                pool.erase(pool.begin()+match);
            }
            auto place=lower_bound(pool.begin(),pool.end(),cost,[](const Member &member,double value){return member.cost<value;});
            int rank=place-pool.begin();
            pool.insert(place,{trial,cost,signature});
            if(pool.size()>24) pool.pop_back();
            if(rank>3 && (match>=0 || rank>10)) continue;
            double limit=record-base*.00015;
            for(int phase=0;phase<9;phase++){
                double gap=relax(trial,limit,phase<2?315:660,1e-10);
                limit+=gap?gap*.98:-base*.0004;
                if(limit>best+base*.00012) break;
            }
            double peak=maximum(trial);
            if(peak<best){
                best=peak;save("scratch/"+to_string(count)+".s"+to_string(tag),trial);
                printf("%d %d %d %d %.15f %.6g\n",count,tag,cycle,step,best,best-record);fflush(stdout);
            }
        }
        printf("cycle %d %d %d %.6g %.6g\n",count,tag,cycle,pressure,pool.front().cost);fflush(stdout);
    }
}
int main(int argc,char **argv){
    return streams(argc,argv,breed);
}
