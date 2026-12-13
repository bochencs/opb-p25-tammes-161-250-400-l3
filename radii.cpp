#define RADII
#define BILLIARDS
#include "population.cpp"

void distort(Points &points,double base,double target){
    int count=points.size(),mode=rng()%6;
    radii.assign(count,1.);
    Vec center=points[rng()%count];
    double range=base*pow(35.,uniform());
    double amplitude=pow(10.,-1.85+1.6*uniform());
    if(mode<3){
        int index=rng()%count,other=rng()%count;
        radii[index]=.05+uniform()*.6;
        radii[other]=1.2+uniform()*.53;
        if(mode==1) points[index]=(points[other]+randomPoint()*sqrt(base)).unit();
        if(mode==2) for(int extra=0;extra<3;extra++) radii[rng()%count]=.45+uniform();
    }else{
        for(int index=0;index<count;index++){
            double gap=1-center.dot(points[index]);
            if(mode==3 || gap<range) radii[index]+=amplitude*(2*uniform()-1);
        }
    }
    double average=0;
    for(double radius:radii) average+=radius*radius;
    for(auto &radius:radii) radius*=sqrt(count/average);
    double limit=target-base*.022;
    extension=sqrt(2-2*limit)*max(1.e-8,*max_element(radii.begin(),radii.end())-1);
    relax(points,limit,105,1e-5);
    if(rng()%2){
        for(auto &radius:radii) radius=1+(radius-1)*.38;
        extension*=.38;
        relax(points,limit,80,1e-5);
    }
    extension=0;
}
void exploreRadii(int count,int tag,int cycles){
    double record=targetRecord(count);
    double base=1-record,best=1;
    Points initial(count),grad(count);
    ifstream source("checkpoints/"+to_string(count));
    for(auto &point:initial) source>>point.x>>point.y>>point.z;
    if(!source) exit(2);
    for(int cycle=0;cycle<cycles;cycle++){
        rng.seed(100000000ULL*count+1000000ULL*tag+cycle);
        double pressure=pow(10.,-3.65+2.1*uniform());
        double target=record-base*pressure;
        Points current=initial;
        if(cycle%3){
            current=seed(count,1,false,false);
            relax(current,record-base*.12,220,1e-6);
        }
        Points leader=current;
        double low=1,cost=1;
        for(int step=0;step<500;step++){
            if(step%100==0){current=leader;cost=low;}
            Points trial=current;
            if(step%4) distort(trial,base,target);
            else if(step) mutate(trial,base,pressure);
            relax(trial,target,185,1.e-6);
            Energy energy{target,.02,0,0,{},{}};
            double score=sqrt(energy.eval(trial,grad)/count)/base;
            double temperature=.00065*pow(.015,(step%100)/100.);
            if(score<cost-temperature*log(uniform())){current=trial;cost=score;}
            if(score>=low && step%50) continue;
            if(score<low){low=score;leader=trial;}
            double limit=record-base*.00007;
            for(int phase=0;phase<7;phase++){
                double gap=relax(trial,limit,phase<2?300:560,1e-10);
                limit+=gap?gap*.98:-base*.00025;
                if(limit>best+base*.00007) break;
            }
            double result=maximum(trial);
            if(result<best){
                best=result;save("scratch/"+to_string(count)+".r"+to_string(tag),trial);
                printf("%d %d %d %d %.15f %.6g\n",count,tag,cycle,step,best,best-record);fflush(stdout);
            }
        }
    }
}
int main(int argc,char **argv){
    return streams(argc,argv,exploreRadii);
}
