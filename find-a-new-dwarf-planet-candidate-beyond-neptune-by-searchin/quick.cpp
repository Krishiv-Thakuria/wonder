// Variational Sun + planetary systems integration for initial orbit vetting.
// Same four-day DE440s interpolant as orbit.py. Use RK4 on the state and
// state-transition matrix. Final checks use the slower adaptive integrator.
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>
#include <numeric>

constexpr double light=299792.458*86400/149597870.7;
constexpr double AS=206264.80624709636;
struct State { double r[3][7],v[3][7]; };
struct Field {
    const double *poly,*mu;
    double start;
    int intervals;
    bool rate(double t,const State &y,State &out)const{
        int k=int((t-start)/4);
        if(k<0||k>=intervals)return false;
        double u=t-start-4*k;
        double force[3]={},mat[3][3]={};
        for(int m=0;m<10;++m){
            double d[3],r2=0;
            for(int i=0;i<3;++i){
                auto a=poly+((k*10+m)*3+i)*4;
                d[i]=((a[0]*u+a[1])*u+a[2])*u+a[3]-y.r[i][0];
                r2+=d[i]*d[i];
            }
            if(!(r2>1.0))return false;
            double g=mu[m]/(r2*std::sqrt(r2));
            for(int i=0;i<3;++i){
                force[i]+=d[i]*g;
                for(int j=0;j<3;++j)mat[i][j]+=3*g*d[i]*d[j]/r2;
                mat[i][i]-=g;
            }
        }
        for(int i=0;i<3;++i){
            for(int j=0;j<7;++j)out.r[i][j]=y.v[i][j];
            out.v[i][0]=force[i];
            for(int j=1;j<7;++j)
                out.v[i][j]=mat[i][0]*y.r[0][j]+mat[i][1]*y.r[1][j]+mat[i][2]*y.r[2][j];
        }
        return true;
    }
};
inline State shift(const State &x,const State &y,double h){
    State z;
    for(int i=0;i<3;++i)for(int j=0;j<7;++j){
        z.r[i][j]=x.r[i][j]+h*y.r[i][j];
        z.v[i][j]=x.v[i][j]+h*y.v[i][j];
    }
    return z;
}
inline bool step(const Field &f,State &y,double t,double h){
    State a,b,c,d;
    if(!f.rate(t,y,a)||!f.rate(t+h/2,shift(y,a,h/2),b)||
       !f.rate(t+h/2,shift(y,b,h/2),c)||!f.rate(t+h,shift(y,c,h),d))return false;
    for(int i=0;i<3;++i)for(int j=0;j<7;++j){
        y.r[i][j]+=h/6*(a.r[i][j]+2*(b.r[i][j]+c.r[i][j])+d.r[i][j]);
        y.v[i][j]+=h/6*(a.v[i][j]+2*(b.v[i][j]+c.v[i][j])+d.v[i][j]);
    }
    return true;
}
extern "C" int evaluate(const double *poly,const double *mu,double start,int intervals,
                        const double *state,double epoch,const double *obs,int n,double dt,double *out){
    Field f{poly,mu,start,intervals};
    State y0{};
    double d2=0;
    for(int i=0;i<3;++i){
        y0.r[i][0]=state[i];y0.r[i][1+i]=1;
        y0.v[i][0]=state[i+3];y0.v[i][4+i]=1;
        d2+=state[i]*state[i];
    }
    double delay=std::sqrt(d2)/light;
    std::vector<int> seq(n);
    std::iota(seq.begin(),seq.end(),0);
    std::sort(seq.begin(),seq.end(),[obs](int i,int j){return obs[13*i]<obs[13*j];});
    for(int dir:{-1,1}){
        double t=epoch;
        State y=y0;
        for(int z=0;z<n;++z){
            int id=seq[dir==1?z:n-1-z];
            const double *a=obs+13*id;
            double target=a[0]-delay;
            if((target<epoch)!=(dir<0))continue;
            while(std::abs(target-t)>dt){
                if(!step(f,y,t,dir*dt))return 1;
                t+=dir*dt;
            }
            if(!step(f,y,t,target-t))return 1;
            t=target;
            State at=y;
            double u[3],rho=0,te=t;
            for(int loop=0;loop<3;++loop){
                double r2=0;
                for(int i=0;i<3;++i){
                    u[i]=at.r[i][0]-a[1+i];
                    r2+=u[i]*u[i];
                }
                rho=std::sqrt(r2);
                if(loop<2){
                    double next=a[0]-rho/light;
                    if(!step(f,at,te,next-te))return 1;
                    te=next;
                }
            }
            if(!(rho>5))return 2;
            double rv=0;
            for(int i=0;i<3;++i){u[i]/=rho;rv+=u[i]*at.v[i][0];}
            double J[3][6];
            for(int j=0;j<6;++j){
                double ur=0;
                for(int i=0;i<3;++i)ur+=u[i]*at.r[i][j+1];
                double dd=-ur/(light+rv);
                for(int i=0;i<3;++i)
                    J[i][j]=(at.r[i][j+1]+dd*at.v[i][0]-u[i]*(ur+dd*rv))/rho;
            }
            for(int k=0;k<2;++k){
                double *r=out+(2*id+k)*7;
                std::fill(r,r+7,0.);
                for(int i=0;i<3;++i){
                    double b=AS*a[7+3*k+i];
                    r[0]+=b*(u[i]-a[4+i]);
                    for(int j=0;j<6;++j)r[1+j]+=b*J[i][j];
                }
            }
        }
    }
    return 0;
}
