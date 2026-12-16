// Relative to the host, Newtonian point masses in one plane. G M_star = 1.
// Longitude zero is the ray to the observer. Only mid-transit times are used.
#include <cmath>
#include <algorithm>
struct V {
    double x,y;
    V operator+(V b)const{return {x+b.x,y+b.y};}
    V operator-(V b)const{return {x-b.x,y-b.y};}
    V operator*(double v)const{return {x*v,y*v};}
    double norm2()const{return x*x+y*y;}
    V force()const{double q=norm2();return *this*(1/(q*std::sqrt(q)));}
};
struct S {
    V a,b,u,v;
    S operator+(S d)const{return {a+d.a,b+d.b,u+d.u,v+d.v};}
    S operator*(double f)const{return {a*f,b*f,u*f,v*f};}
};
static S rate(S s,double m,double n){
    V A=s.a.force(),B=s.b.force(),D=(s.b-s.a).force();
    V host=A*m+B*n;
    return {s.u,s.v,D*n-A-host,(B+D*m+host)*(-1)};
}
static double crossing(double x,double y,double u,double v){
    double z=x/(x-y);
    for(int i=0;i<3;i++){
        double w=1-z;
        double fx=w*w*(1+2*z)*x+z*z*(3-2*z)*y+w*w*z*u-z*z*w*v;
        double df=6*z*w*(y-x)+w*(1-3*z)*u+z*(3*z-2)*v;
        z-=fx/df;
    }
    return z;
}
extern "C" double integrate(double m,double n,const double* start,double h,int steps,double* times,int* count){
    S origin={{start[0],start[1]},{start[2],start[3]},{start[4],start[5]},{start[6],start[7]}};
    double closest=1e30;
    count[0]=count[1]=0;
    for(int dir:{-1,1}){
        S z=origin;
        double step=h*dir;
        for(int j=0;j<steps;j++){
            S k1=rate(z,m,n);
            S k2=rate(z+k1*(.5*step),m,n);
            S k3=rate(z+k2*(.5*step),m,n);
            S k4=rate(z+k3*step,m,n);
            S q=z+(k1+k2*2+k3*2+k4)*(step/6.0);
            closest=std::min(closest,(q.a-q.b).norm2());
            if(!std::isfinite(q.b.x+q.a.x))return -1;
            if(q.a.y>0&&z.a.x*dir<0&&q.a.x*dir>=0){
                if(count[0]>=128)return -2;
                times[count[0]++]=step*(j+crossing(z.a.x,q.a.x,z.u.x*step,q.u.x*step));
            }
            if(q.b.y>0&&z.b.x*dir<0&&q.b.x*dir>=0){
                if(count[1]>=128)return -2;
                times[128+count[1]++]=step*(j+crossing(z.b.x,q.b.x,z.v.x*step,q.v.x*step));
            }
            z=q;
        }
    }
    return std::sqrt(closest);
}
