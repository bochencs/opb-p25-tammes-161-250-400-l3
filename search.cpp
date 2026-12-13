#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <thread>
#include <vector>
using namespace std;
struct Vec {
    double x,y,z;
    Vec operator+(Vec other) const {return {x+other.x,y+other.y,z+other.z};}
    Vec operator-(Vec other) const {return {x-other.x,y-other.y,z-other.z};}
    Vec operator*(double scale) const {return {x*scale,y*scale,z*scale};}
    double dot(Vec other) const {return x*other.x+y*other.y+z*other.z;}
    Vec unit() const {return *this*(1/sqrt(dot(*this)));}
};
using Points=vector<Vec>;
double inner(const Points &left,const Points &right){
    double sum=0;
    for(size_t index=0;index<left.size();index++) sum+=left[index].dot(right[index]);
    return sum;
}
void add(Points &dest,const Points &src,double scale){
    for(size_t index=0;index<src.size();index++) dest[index]=dest[index]+src[index]*scale;
}
struct Transform {
    double cosine,sine,sign,vertical;
    int permutation=0;
    Vec apply(Vec vec) const {
        if(permutation==1) vec={vec.y,vec.z,vec.x};
        if(permutation==2) vec={vec.z,vec.x,vec.y};
        return {cosine*vec.x-sign*sine*vec.y,sine*vec.x+sign*cosine*vec.y,vertical*vec.z};
    }
    Vec back(Vec vec) const {
        Vec image{cosine*vec.x+sine*vec.y,sign*(cosine*vec.y-sine*vec.x),vertical*vec.z};
        if(permutation==1) return {image.z,image.x,image.y};
        if(permutation==2) return {image.y,image.z,image.x};
        return image;
    }
};
thread_local Points fixedSites;
#ifdef RADII
thread_local vector<double> radii;
thread_local double extension;
#endif
#ifdef MODES
thread_local Points direction;
thread_local double displacement,stiffness;
#endif
thread_local vector<Transform> groupOps;
thread_local int poles;
thread_local bool originalSkin;
struct Link {int first,second,operation;};
struct Energy {
    double limit,skin,peak,weight;
    Points old;
    vector<Link> edges;
    double eval(const Points &pos,Points &grad){
        int count=pos.size();
        bool refresh=old.empty();
        for(int idx=0;!refresh && idx<count;idx++) refresh=pos[idx].dot(old[idx])<1-skin*skin/8;
        if(refresh){
            old=pos; edges.clear();
            double cutoff=sqrt(2-2*limit)+skin;
#ifdef RADII
            cutoff+=extension;
#endif
            for(int first=0;first<count;first++) for(int second=0;second<first;second++)
                if(pos[first].dot(pos[second])>1-cutoff*cutoff/2) edges.push_back({first,second,-1});
            for(int op=1;op<int(groupOps.size());op++) for(int second=0;second<count;second++){
                Vec image=groupOps[op].apply(pos[second]);
                for(int first=second;first<count;first++) if(pos[first].dot(image)>1-cutoff*cutoff/2) edges.push_back({first,second,op});
            }
        }
        fill(grad.begin(),grad.end(),Vec{});
        double sum=0; peak=-2; weight=0;
        for(auto [first,second,op]:edges){
            Vec diff=pos[first]-(op<0?pos[second]:groupOps[op].apply(pos[second]));
            double gap=(1-limit)-0.5*diff.dot(diff);
#ifdef RADII
            if(extension){
                double factor=(radii[first]+radii[second])*.5;
                gap+=(1-limit)*(factor*factor-1);
            }
#endif
            peak=max(peak,gap);
            if(gap<=0) continue;
            double load=first==second?gap*0.5:gap;
            weight+=load; sum+=gap*load;
            grad[first]=grad[first]-diff*load;
            grad[second]=grad[second]+(op<0?diff:groupOps[op].back(diff))*load;
        }
        if(poles) for(int idx=0;idx<count;idx++){
            double sign=poles==2 && pos[idx].z<0?-1:1;
            double gap=sign*pos[idx].z-limit;
            if(gap>0){weight+=gap; sum+=gap*gap; grad[idx].z+=gap*sign;}
        }
        for(auto site:fixedSites) for(int idx=0;idx<count;idx++){
            double gap=site.dot(pos[idx])-limit;
            if(gap>0){weight+=gap;sum+=gap*gap;grad[idx]=grad[idx]+site*gap;}
        }
#ifdef MODES
        if(stiffness){
            double deviation=inner(pos,direction)-displacement;
            sum+=stiffness*deviation*deviation;
            add(grad,direction,stiffness*deviation);
        }
#endif
        for(int idx=0;idx<count;idx++) grad[idx]=grad[idx]-pos[idx]*grad[idx].dot(pos[idx]);
        return sum*0.5;
    }
};
double relax(Points &pos,double target,int steps,double tol){
    int count=pos.size();
    Energy energy{target,originalSkin?0.68/sqrt(count):0.26*sqrt(1-target),0,0,{},{}};
    Points grad(count),trial(count),next(count),dir(count);
    constexpr int memory=7;
    array<Points,memory> move,change;
    double rho[memory],alpha[memory];
    int stored=0,head=0;
    double value=energy.eval(pos,grad),scale=0.2/(1-target);
    for(int iter=0;iter<steps && value>0;iter++){
        if(inner(grad,grad)<value*tol*(1-target)) break;
        dir=grad;
        for(int offset=1;offset<=stored;offset++){
            int slot=(head+memory-offset)%memory;
            alpha[slot]=inner(dir,move[slot])*rho[slot]; add(dir,change[slot],-alpha[slot]);
        }
        for(auto &vec:dir) vec=vec*(-scale);
        for(int offset=stored;offset>0;offset--){
            int slot=(head+memory-offset)%memory;
            add(dir,move[slot],-alpha[slot]-inner(dir,change[slot])*rho[slot]);
        }
        double step=1,updated;
        for(;;){
            for(int idx=0;idx<count;idx++) trial[idx]=(pos[idx]+dir[idx]*step).unit();
            updated=energy.eval(trial,next);
            if(updated<value || step<1e-7) break;
            step*=0.5;
        }
        move[head]=trial; add(move[head],pos,-1);
        change[head]=next; add(change[head],grad,-1);
        double curvature=inner(move[head],change[head]);
        if(curvature>1e-40){
            rho[head]=1/curvature; scale=curvature/inner(change[head],change[head]);
            stored=min(memory,stored+1); head=(head+1)%memory;
        }else stored=0;
        value=updated; grad.swap(next); pos.swap(trial);
    }
    return energy.weight ? 2*value/energy.weight : 0;
}
thread_local mt19937_64 rng;
double uniform(){return generate_canonical<double,53>(rng);}
Vec sphere(double height,double angle){
    double radius=sqrt(1-height*height);
    return {radius*cos(angle),radius*sin(angle),height};
}
Vec randomPoint(){return sphere(2*uniform()-1,6.283185307179586*uniform());}
Points seed(int count,int order,bool reflect,bool spiral){
    Points pos;
    if(count%order) pos.push_back({0,0,1});
    if(count%order==2) pos.push_back({0,0,-1});
    int groups=count/order;
    for(int group=0;group<groups;group++){
        double height=spiral ? (group+0.5)*2/groups-1 : 2*uniform()-1;
        double angle=spiral ? group*2.399963229728653/order : uniform()*6.283185307179586;
        for(int copy=0;copy<order;copy++) pos.push_back(sphere(reflect && copy%2 ? -height:height,angle+6.283185307179586*copy/order));
    }
    return pos;
}
double maximum(const Points &pos){
    double peak=-1;
    for(size_t first=0;first<pos.size();first++) for(size_t second=0;second<first;second++) peak=max(peak,pos[first].dot(pos[second]));
    return peak;
}
void save(string path,const Points &pos){
    ofstream out(path+".new"); out<<setprecision(17);
    for(Vec vec:pos) out<<vec.x<<' '<<vec.y<<' '<<vec.z<<'\n';
    out.close(); rename((path+".new").c_str(),path.c_str());
}
void surgery(int count,double record,int rounds,int offset,Points champion){
    string path="scratch/"+to_string(count)+"-"+to_string(offset);
    rng.seed(count*1000000ULL+offset);
    double best=maximum(champion),base=1-record;
    Points current=champion;
    double cost=best;
    for(int round=0;round<rounds;round++){
        if(round%75==0){current=champion;cost=best;}
        Points pos=current;
        int index=rng()%count;
        Vec center=pos[index];
        double amplitude=pow(10.,-2.7+uniform()*2.3)*sqrt(base);
        double radius=base*pow(10.,uniform()*1.8-0.4);
        int mode=rng()%6;
        if(mode<=1){
            vector<pair<double,int>> neighbors;
            for(int other=0;other<count;other++) if(other!=index) neighbors.emplace_back(center.dot(pos[other]),other);
            sort(neighbors.rbegin(),neighbors.rend());
            if(mode==0){
                Vec first=pos[neighbors[rng()%4].second],second=pos[neighbors[rng()%5].second];
                Vec normal{first.y*second.z-first.z*second.y,first.z*second.x-first.x*second.z,first.x*second.y-first.y*second.x};
                if(normal.dot(normal)<1e-9) continue;
                normal=normal.unit();
                if(abs(normal.dot(center))>0.35*sqrt(base)) continue;
                pos[index]=center-normal*(2*normal.dot(center));
            }else{
                int other=neighbors[2+rng()%4].second;
                Vec shift=(pos[other]-center).unit()*amplitude;
                pos[index]=(center+shift).unit();pos[other]=(pos[other]-shift).unit();
            }
        }else{
            if(mode==2) radius=2;
            Vec axis=randomPoint();
            for(auto &vec:pos) if(vec.dot(center)>1-radius) vec=(vec+(mode==3?axis:randomPoint())*amplitude).unit();
        }
        double pressure=pow(10.,uniform()*2.5-5.5);
        if(round%3==0) relax(pos,best-base*pressure*10,90,1e-7);
        double target=best-base*pressure;
        double gap=relax(pos,target,240,1e-9);
        double estimate=target+gap;
        if(estimate>best+base*pressure*2) continue;
        if(estimate<cost-base*pressure*0.18*log(uniform())){current=pos;cost=estimate;}
        if(estimate>best+base*pressure*0.02) continue;
        for(int phase=0;phase<7;phase++){
            target+=gap*0.98;
            gap=relax(pos,target,phase<2?400:800,1e-11);
            if(target+gap>best+base*1e-8 || gap<1e-13) break;
        }
        double result=maximum(pos);
        if(result<best){
            best=result; champion=pos; current=pos;cost=best;save(path,pos);
            printf("%d %d %d %.15f gap %.5g\n",count,offset,round,best,best-record);fflush(stdout);
        }
    }
}
void evolve(int count,double record,int rounds,int offset,Points initial){
    string path="scratch/"+to_string(count)+"-"+to_string(offset);
    double best=maximum(initial),base=1-record;
    rng.seed(count*1000000ULL+offset);
    Points current=initial,champion=initial;
    double cost=1;
    for(int round=0;round<rounds;round++){
        if(round%100==0){current=champion; cost=1;}
        Points pos=current;
        Vec center=randomPoint();
        double radius=base*(1+uniform()*25),strength=sqrt(base)*pow(10.,uniform()*2-1.7);
        int mode=rng()%5;
        if(mode==0) radius=2;
        if(mode==1){
            int worst=0;
            double peak=-1;
            for(int first=0;first<count;first++) for(int second=0;second<first;second++){
                double dot=pos[first].dot(pos[second]);
                if(dot>peak){peak=dot; worst=first;}
            }
            center=pos[worst];
        }
        if(mode==2){
            int index=rng()%count;
            double empty=1;
            for(int sample=0;sample<150;sample++){
                Vec candidate=randomPoint(); double closest=-1;
                for(Vec vec:pos) closest=max(closest,vec.dot(candidate));
                if(closest<empty){empty=closest; center=candidate;}
            }
            pos[index]=center;
        }else if(mode==3){
            double angle=uniform()*2.8;
            for(auto &vec:pos) if(vec.dot(center)>1-radius){
                Vec cross{center.y*vec.z-center.z*vec.y,center.z*vec.x-center.x*vec.z,center.x*vec.y-center.y*vec.x};
                vec=vec*cos(angle)+cross*sin(angle)+center*(center.dot(vec)*(1-cos(angle)));
            }
        }else for(auto &vec:pos) if(vec.dot(center)>1-radius) vec=(vec+randomPoint()*strength).unit();
        double pressure=pow(10.,uniform()*2.8-3.6);
        relax(pos,record-base*pressure,130,1e-6);
        double target=record-base*0.0002;
        double gap=relax(pos,target,255,1e-8);
        target+=gap*0.98;
        if(target<best+base*0.001 || target<cost){
            gap=relax(pos,target,250,1e-9); target+=gap*0.98;
        }
        if(target<cost-base*(0.00002+0.001*pow(uniform(),3))*log(uniform())){current=pos;cost=target;}
        if(target>best+base*0.0002) continue;
        for(int phase=0;phase<5;phase++){
            gap=relax(pos,target,450,1e-10);
            target+=gap?gap*0.98:-base*0.0003;
            if(target>best+base*1e-6) break;
        }
        double result=maximum(pos);
        if(result<best){
            best=result; champion=pos; save(path,pos);
            printf("%d %d %d %.15f gap %.5g\n",count,offset,round,best,best-record);fflush(stdout);
        }
    }
}
void symmetric(int count,double record,int rounds,int tag){
    string path="scratch/"+to_string(count)+"-"+to_string(tag);
    double best=1,base=1-record;
    Points current;
    double cost=1,pressure=0;
    int start=getenv("START")?stoi(getenv("START")):0;
    for(int round=start;round<start+rounds;round++){
        rng.seed(count*100000000ULL+tag*100000ULL+round);
        int order=2+rng()%5,kind=rng()%4;
        int copies=kind==0?order:2*order;
        poles=count%copies;
        if(poles>2 || (poles==1 && kind!=0)) continue;
        groupOps.clear();
        for(int copy=0;copy<copies;copy++){
            double angle=6.283185307179586*(copy+((copy>=order && kind==2)?0.5:0))/order;
            groupOps.push_back({cos(angle),sin(angle),copy>=order && kind==1?-1.:1.,copy>=order?-1.:1.});
        }
        Points pos(count/copies);
        for(auto &vec:pos) vec=randomPoint();
        if(tag>=110){
            cost=1;pressure=base*pow(10.,-3+uniform()*1.9);
            for(int hop=0;hop<180;hop++){
                Points trial=hop?current:pos;
                if(hop){
                    int index=rng()%trial.size();
                    if(rng()%3==0) trial[index]=randomPoint();
                    else{
                        Vec center=trial[index];
                        double radius=base*(1+uniform()*12);
                        for(auto &vec:trial){
                            double closest=-1;
                            for(auto op:groupOps) closest=max(closest,op.apply(vec).dot(center));
                            if(closest>1-radius) vec=(vec+randomPoint()*(sqrt(base)*(0.5+uniform()))).unit();
                        }
                    }
                }
                if(hop%5==0) relax(trial,record-base*0.075,85,1e-5);
                relax(trial,record-pressure,175,1e-6);
                Points grad(trial.size());
                Energy energy{record-pressure,0.01,0,0,{},{}};
                double score=sqrt(energy.eval(trial,grad)/trial.size());
                if(score<cost-base*0.001*pow(0.015,hop/180.)*log(uniform())){current=trial;cost=score;}
            }
            pos=current;
        }else relax(pos,record-base*(0.015+uniform()*0.29),320,1e-7);
        double target=record-base*0.001;
        for(int phase=0;phase<6;phase++){
            double gap=relax(pos,target,phase<2?220:400,1e-9);
            target+=gap?gap*0.98:-base*0.001;
            if(target>best+base*0.0005) break;
        }
        if(target>best+base*0.0005) continue;
        Points full;
        for(int pole=0;pole<poles;pole++) full.push_back({0,0,pole?-1.:1.});
        for(auto vec:pos) for(auto op:groupOps) full.push_back(op.apply(vec));
        groupOps.clear();poles=0;
        double result=maximum(full);
        if(result<best){
            best=result;save(path,full);
            printf("%d %d %d order %d kind %d %.15f gap %.5g\n",count,tag,round,order,kind,best,best-record);fflush(stdout);
        }
    }
}
void walk(int count,double record,int rounds,int tag){
    string path="scratch/"+to_string(count)+"-"+to_string(tag);
    rng.seed(count*1000000ULL+tag);
    double best=1,base=1-record;
    Points current,local;
    double cost=1,lowest=1,pressure=0;
    int cycle=600;
    for(int round=0;round<rounds;round++){
        if(round%cycle==0){
            int order=1+rng()%6;
            if(count%order>2) order=1;
            current=seed(count,order,order%2==0 && count%order!=1 && rng()%2,false);
            relax(current,record-base*(0.02+uniform()*0.20),300,1e-6);
            pressure=base*pow(10.,-3.4+2.2*uniform());
            cost=lowest=1;
        }else if(round%90==0){current=local;cost=lowest;}
        Points pos=current;
        int mode=rng()%7;
        Vec center=pos[rng()%count];
        double radius=base*(1+24*uniform()*uniform());
        double strength=sqrt(base)*(0.24+uniform()*1.25);
        if(mode==0 || mode==1){
            int index=rng()%count;
            double empty=1;
            for(int sample=0;sample<80;sample++){
                Vec candidate=randomPoint();double closest=-1;
                for(auto vec:pos) closest=max(closest,vec.dot(candidate));
                if(closest<empty){empty=closest;center=candidate;}
            }
            pos[index]=center;
        }else if(mode==2){
            double angle=0.35+uniform()*1.8;
            for(auto &vec:pos) if(vec.dot(center)>1-radius){
                Vec cross{center.y*vec.z-center.z*vec.y,center.z*vec.x-center.x*vec.z,center.x*vec.y-center.y*vec.x};
                vec=vec*cos(angle)+cross*sin(angle)+center*(center.dot(vec)*(1-cos(angle)));
            }
        }else if(mode==3){
            Vec shift=randomPoint()*strength;
            for(auto &vec:pos) if(vec.dot(center)>1-radius) vec=(vec+shift).unit();
        }else if(round%cycle) for(auto &vec:pos) if(vec.dot(center)>1-radius) vec=(vec+randomPoint()*strength).unit();
        if(round%3==1) relax(pos,record-0.075*base,65,1e-5);
        double target=record-pressure;
        relax(pos,target,165,1e-6);
        Energy energy{target,0.02,0,0,{},{}};
        Points grad(count);
        double score=sqrt(energy.eval(pos,grad)/count);
        double temperature=base*0.00042*pow(0.06,(round%90)/90.);
        if(score<cost-temperature*log(uniform())){cost=score;current=pos;}
        if(score>=lowest && round%60) continue;
        if(score<lowest){lowest=score;local=pos;}
        target=record-base*0.0005;
        for(int phase=0;phase<6;phase++){
            double gap=relax(pos,target,phase<2?250:450,1e-9);
            target+=gap?gap*0.98:-base*0.001;
            if(target>best+base*0.0003) break;
        }
        double result=maximum(pos);
        if(result<best){
            best=result;save(path,pos);
            printf("%d %d %d %.15f gap %.5g\n",count,tag,round,best,best-record);fflush(stdout);
        }
    }
}
void basin(int count,double record,int rounds,int tag,Points initial){
    rng.seed(count*1000000ULL+tag);
    string path="scratch/"+to_string(count)+"-"+to_string(tag);
    double base=1-record,best=maximum(initial);
    Points current=initial,champion=initial,grad(count);
    double cost=1,pressure=0,temperature=0;
    for(int round=0;round<rounds;round++){
        if(round%400==0){
            pressure=pow(10.,-3.3+2*uniform());
            temperature=pow(10.,-4.3+1.5*uniform());
            current=champion;cost=1;
        }
        Points pos=current;
        int mode=rng()%8;
        int index=rng()%count;
        Vec center=pos[index];
        double scale=sqrt(base),radius=base*(1+uniform()*18);
        if(round%400){
            if(mode==0){
                Vec axis=randomPoint();
                double angle=(uniform()-0.5)*2*scale;
                for(auto &vec:pos) if(vec.dot(center)>1-radius){
                    Vec cross{axis.y*vec.z-axis.z*vec.y,axis.z*vec.x-axis.x*vec.z,axis.x*vec.y-axis.y*vec.x};
                    vec=vec*cos(angle)+cross*sin(angle)+axis*(axis.dot(vec)*(1-cos(angle)));
                }
            }else if(mode<3){
                double far=1;
                for(int sample=0;sample<110;sample++){
                    Vec candidate=mode==1?randomPoint():(center+randomPoint()*(scale*4)).unit();
                    double closest=-1;
                    for(auto vec:pos) closest=max(closest,vec.dot(candidate));
                    if(closest<far){far=closest;pos[index]=candidate;}
                }
            }else if(mode<6){
                vector<pair<double,int>> neighbors;
                for(int other=0;other<count;other++) if(other!=index) neighbors.emplace_back(center.dot(pos[other]),other);
                partial_sort(neighbors.begin(),neighbors.begin()+7,neighbors.end(),greater<pair<double,int>>());
                int other=neighbors[rng()%7].second;
                Vec mean=(center+pos[other]).unit();
                Vec cross{mean.y*center.z-mean.z*center.y,mean.z*center.x-mean.x*center.z,mean.x*center.y-mean.y*center.x};
                Vec shift=cross.unit()*(scale*(0.35+uniform()*0.50));
                pos[index]=(mean+shift).unit();pos[other]=(mean-shift).unit();
            }else{
                double strength=scale*(0.3+uniform());
                for(auto &vec:pos) if(vec.dot(center)>1-radius) vec=(vec+randomPoint()*strength).unit();
            }
        }
        double target=record-base*pressure;
        if(round%5==0) relax(pos,record-base*0.08,55,1e-6);
        relax(pos,target,145,1e-6);
        Energy energy{target,0.01,0,0,{},{}};
        double score=sqrt(energy.eval(pos,grad)/count)/base;
        if(score>cost-temperature*pow(0.04,(round%400)/400.)*log(uniform())) continue;
        current=pos;cost=score;
        if(score>pressure*1.2+0.001 && round%30) continue;
        target=record-base*0.00015;
        for(int phase=0;phase<6;phase++){
            double gap=relax(pos,target,phase<2?250:450,1e-9);
            target+=gap?gap*0.98:-base*0.001;
            if(target>best+base*0.00005) break;
        }
        double result=maximum(pos);
        if(result<best){
            best=result;champion=pos;save(path,pos);
            printf("%d %d %d %.15f gap %.5g\n",count,tag,round,best,best-record);fflush(stdout);
        }
    }
}
Points equatorial(int count,int round){
    Points pos;
    int order=1+rng()%6;
    while(order>1 && count%order!=0 && count%order!=2) order--;
    int fixed=count%order;
    if(fixed){pos.push_back({0,0,1});pos.push_back({0,0,-1});}
    int rings=(count-fixed)/order;
    int belt=rings%2;
    bool mirror=round%3==0 || order==1;
    if(mirror){
        int maxBelt=int(1.69*sqrt(count)/order);
        belt+=2*(rng()%(maxBelt/2+1));
    }else if(belt==0 && rng()%2) belt=2;
    for(int index=0;index<belt*order;index++) pos.push_back(sphere(0,6.283185307179586*index/(belt*order)));
    for(int index=0;index<(rings-belt)/2;index++){
        double angle=uniform()*6.283185307179586,height=uniform();
        for(int copy=0;copy<order;copy++){
            double shift=6.283185307179586*copy/order;
            pos.push_back(sphere(height,shift+angle));
            pos.push_back(sphere(-height,shift+(mirror?angle:-angle)));
        }
    }
    return pos;
}
void run(int count,double record,int rounds,int offset){
    originalSkin=(offset>=0 && offset<100000) || offset==-1 || offset==-2 || offset==-10;
    bool belt=offset>=300000;
    if(!belt && offset>=200000){walk(count,record,rounds,offset/1000);return;}
    if(!belt && offset>=100000){symmetric(count,record,rounds,offset/1000);return;}
    vector<int> orders;
    for(int order=1;order<=12;order++) if(count%order<=2) orders.push_back(order);
    Points previous(count);
    ifstream input("scratch/"+to_string(count)+(getenv("FROM")?getenv("FROM"):""));
    for(auto &vec:previous) input>>vec.x>>vec.y>>vec.z;
    double best=input?maximum(previous):1,base=1-record;
    if(belt) best=1;
    if(offset<0 && !input){cerr<<"Missing input for "<<count<<'\n';exit(1);}
    if(offset<=-300){basin(count,record,rounds,-offset,previous);return;}
    if(offset<=-10){surgery(count,record,rounds,-offset,previous);return;}
    if(offset<0){evolve(count,record,rounds,-offset,previous);return;}
    int start=getenv("START")?stoi(getenv("START")):offset;
    for(int round=start;round<rounds+start;round++){
        rng.seed(count*1000000ULL+round);
        int order=round%4==0 ? 1:orders[rng()%orders.size()];
        bool reflect=order%2==0 && count%order!=1 && rng()%2;
        Points pos=seed(count,order,reflect,round%4==0);
        if(round%4==0 && round) for(auto &vec:pos) vec=(vec+randomPoint()*(uniform()*sqrt(base))).unit();
        if(belt) pos=equatorial(count,round);
        else if(offset && round%3==0 && best<1){
            pos=previous;
            Vec center=randomPoint();
            double cutoff=1-uniform()*0.65, strength=sqrt(base)*(0.25+uniform()*1.25);
            for(auto &vec:pos) if(vec.dot(center)>cutoff) vec=(vec+randomPoint()*strength).unit();
        }
        double compression=offset ? 0.01+uniform()*0.15:0.04+uniform()*0.32;
        relax(pos,record-base*compression,offset?310:180,1e-6);
        double target=record;
        for(int phase=0;phase<7;phase++){
            double gap=relax(pos,target,phase<2?180:350,1e-9);
            if(!gap) target-=base*0.001;
            else target+=gap*0.97;
            if(target>best+base*0.0001) break;
        }
        double result=maximum(pos);
        if(result<best){
            best=result; previous=pos; save("scratch/"+to_string(count)+(belt?"-3000":""),pos);
            printf("%d %d C%d%s %.15f gap %.4g\n",count,round,order,reflect?"r":"",best,best-record); fflush(stdout);
        }
    }
}
#ifndef POPULATION
int main(int argc,char **argv){
    if(argc<3 || argc>10) return 1;
    filesystem::create_directories("scratch");
    const int counts[]={72,85,100,110,130,150,161,218,250,400};
    const double records[]={.906849285445,.922004026342,.933385128903,.939026290863,.948266309315,.955020893900,.958127174616,.968881995145,.972802667761,.982905526758};
    vector<thread> pool;
    for(int arg=2;arg<argc;arg++){
        int idx=stoi(argv[arg]);
        if(idx<0 || idx>=10) exit(1);
        pool.emplace_back(run,counts[idx],records[idx],stoi(argv[1]),getenv("OFFSET")?stoi(getenv("OFFSET")):0);
    }
    for(auto &worker:pool) worker.join();
}
#else
double targetRecord(int count){
    switch(count){
        case 130:return .948266309315;
        case 150:return .955020893900;
        case 161:return .958127174616;
        case 218:return .968881995145;
        default:return 0;
    }
}
int streams(int argc,char **argv,void (*execute)(int,int,int),bool prepared=false){
    if(argc<4 || argc>11) return 1;
    int rounds=stoi(argv[1]),tag=stoi(argv[2]);
    if(rounds<=0 || tag<0) return 1;
    vector<int> counts;
    for(int arg=3;arg<argc;arg++){
        int count=stoi(argv[arg]);
        if(!targetRecord(count) && !(prepared && (count==72 || count==85 || count==100 || count==110))) return 1;
        counts.push_back(count);
    }
    filesystem::create_directories("scratch");
    vector<thread> workers;
    for(int count:counts) workers.emplace_back(execute,count,tag++,rounds);
    for(auto &worker:workers) worker.join();
    return 0;
}
#endif
