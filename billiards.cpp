#define BILLIARDS
#include "population.cpp"
#include <queue>

struct Particle {
    Vec point,velocity;
    double time,speed;
    int version;
    Particle at(double now) const {
        double angle=(now-time)*speed;
        double cosine=cos(angle),sine=sin(angle);
        return {point*cosine+velocity*(speed?sine/speed:0),velocity*cosine-point*(speed*sine),now,speed,version};
    }
    void collide(Vec other,double impulse){
        point=point.unit();
        velocity=velocity-(other-point*point.dot(other)).unit()*impulse;
        velocity=velocity-point*velocity.dot(point);
        speed=sqrt(velocity.dot(velocity));version++;
    }
};
struct Event {
    double when;
    int first,second,left,right;
    bool operator<(const Event &other) const{return when>other.when;}
};
double contact(Particle left,Particle right,double start,double end,double diameter,double growth){
    double time=start;
    double bound=pow(left.speed+right.speed,2)+growth*growth;
    for(int iter=0;iter<24 && time<end;iter++){
        auto first=left.at(time),second=right.at(time);
        double angle=diameter+time*growth;
        double gap=cos(angle)-first.point.dot(second.point);
        double closing=growth*sin(angle)+first.velocity.dot(second.point)+second.velocity.dot(first.point);
        if(gap<1.e-12 && closing>0) return time;
        gap=max(0.,gap);
        double root=sqrt(closing*closing+2*gap*bound);
        time+=max(1.e-13,closing>0?2*gap/(root+closing):(root-closing)/bound);
    }
    return end;
}
void grow(Points &points,double goal,double growth,int budget){
    int count=points.size();
    double diameter=acos(min(1.,maximum(points)))-1.e-9;
    vector<Particle> particles;
    for(auto point:points) particles.push_back({point,cross(point,randomPoint()).unit(),0,1,0});
    for(int epoch=0;epoch<100 && diameter<goal && budget>0;epoch++){
        double energy=0;
        for(auto &body:particles) energy+=body.speed*body.speed;
        double scale=sqrt(count/energy),speedLimit=3;
        for(auto &body:particles){
            body.velocity=body.velocity*scale;body.speed*=scale;
            speedLimit=max(speedLimit,body.speed);body.time=0;
        }
        double end=min((goal-diameter)/growth,goal*.24/speedLimit);
        double cutoff=cos(diameter+end*(growth+2*speedLimit));
        priority_queue<Event> events;
        vector<vector<int>> neighbors(count);
        double now=0;
        auto schedule=[&](int first,int second){
            auto &left=particles[first],&right=particles[second];
            double time=contact(left,right,now,end,diameter,growth);
            if(time<end) events.push({time,first,second,left.version,right.version});
        };
        for(int first=0;first<count;first++) for(int second=0;second<first;second++){
            if(particles[first].point.dot(particles[second].point)<cutoff) continue;
            neighbors[first].push_back(second);neighbors[second].push_back(first);
            schedule(first,second);
        }
        while(!events.empty()){
            auto event=events.top();events.pop();
            auto &left=particles[event.first],&right=particles[event.second];
            if(left.version!=event.left || right.version!=event.right) continue;
            now=event.when;
            left=left.at(now);right=right.at(now);
            double impulse=growth+(left.velocity.dot(right.point)+right.velocity.dot(left.point))/sin(diameter+now*growth);
            left.collide(right.point,impulse);right.collide(left.point,impulse);
            if(--budget<=0 || max(left.speed,right.speed)>speedLimit){end=now;break;}
            for(int other:neighbors[event.first]) if(other!=event.second) schedule(event.first,other);
            for(int other:neighbors[event.second]) if(other!=event.first) schedule(event.second,other);
        }
        for(auto &body:particles) body=body.at(end);
        diameter+=end*growth;
    }
    for(int index=0;index<count;index++) points[index]=particles[index].point.unit();
}
void compress(int count,int tag,int rounds){
    double record=targetRecord(count);
    double base=1-record,best=1;
    Points initial(count),grad(count);
    ifstream source("checkpoints/"+to_string(count));
    for(auto &point:initial) source>>point.x>>point.y>>point.z;
    if(!source) exit(2);
    for(int round=0;round<rounds;round++){
        rng.seed(100000000ULL*count+1000000ULL*tag+round);
        Points trial=initial;
        if(round%4){
            trial=seed(count,1,false,round%4==1);
            if(round%4==1) for(auto &point:trial) point=(point+randomPoint()*(sqrt(base)*uniform())).unit();
        }else for(int kick=0;kick<1+round%7;kick++) mutate(trial,base,.004);
        relax(trial,record+base*(.04+uniform()*.25),130,1e-6);
        grow(trial,acos(record),.07+.55*uniform(),count*(5+rng()%14));
        double pressure=base*pow(10.,-2.9+1.6*uniform());
        double low=1,cost=1;
        Points current=trial,leader=trial;
        for(int step=0;step<120;step++){
            trial=step%30?current:leader;
            if(step) mutate(trial,base,pressure/base);
            relax(trial,record-pressure,150,1.e-6);
            Energy energy{record-pressure,.01,0,0,{},{}};
            double score=sqrt(energy.eval(trial,grad)/count);
            if(score<cost-base*.00065*pow(.02,step/120.)*log(uniform())){current=trial;cost=score;}
            if(score>=low && step!=119) continue;
            if(score<low){leader=trial;low=score;}
            if(step%6 && step!=119) continue;
            trial=leader;
            double limit=record-base*.0002;
            for(int phase=0;phase<8;phase++){
                double gap=relax(trial,limit,phase<2?300:600,1e-10);
                limit+=gap?gap*.98:-base*.0005;
                if(limit>best+base*.0002) break;
            }
            double result=maximum(trial);
            if(result<best){
                best=result;save("scratch/"+to_string(count)+".b"+to_string(tag),trial);
                printf("%d %d %d %d %.15f %.6g\n",count,tag,round,step,best,best-record);fflush(stdout);
            }
        }
    }
}
int main(int argc,char **argv){
    return streams(argc,argv,compress);
}
