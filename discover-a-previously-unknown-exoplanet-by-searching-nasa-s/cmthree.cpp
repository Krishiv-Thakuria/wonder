// CM Dra local three-body timing experiment. r = B-A, R = companion - stellar barycenter.
// Length in binary separations, time in days, masses relative to the two stars together.
#include <cmath>
#include <algorithm>
struct Vec {
    double x,y,z;
    Vec operator+(Vec b)const{return {x+b.x,y+b.y,z+b.z};}
    Vec operator*(double k)const{return {k*x,k*y,k*z};}
    Vec field()const{double d=x*x+y*y+z*z;return *this*(1/(d*std::sqrt(d)));}
};
struct Pair {
    Vec r,v,R,V;
    Pair operator+(Pair b)const{return {r+b.r,v+b.v,R+b.R,V+b.V};}
    Pair operator*(double k)const{return {r*k,v*k,R*k,V*k};}
};
struct Force {
    double mu, f, q;
    Pair rate(Pair a)const{
        Vec u=(a.R+a.r*f).field(), w=(a.R+a.r*(f-1)).field();
        Vec acc=a.r.field()*(-mu)+(w+u*(-1))*(mu*q);
        Vec outer=(u*(1-f)+w*f)*(-mu*(1+q));
        return {a.v,acc,a.V,outer};
    }
    Pair step(Pair a,double h)const{
        Pair b=rate(a),c=rate(a+b*(h*.5)),d=rate(a+c*(h*.5)),e=rate(a+d*h);
        return a+(b+c*2+d*2+e)*(h/6.);
    }
};
extern "C" int eclipses(double h,double mu,double f,double q,double inc,
       const double* x,int n,const double* t,double* out){
    if(h<=0 || n<1 || n>500 || q<0 || q>.5 || t[0]<0 || t[n-1]>90) return 1;
    const Force g{mu,f,q};
    const double si=std::sin(inc), co=std::cos(inc);
    const auto dot=[&](Vec a,Vec b){return a.x*b.x+(a.y*si+a.z*co)*(b.y*si+b.z*co);};
    Pair a={{x[0],x[1],x[2]},{x[3],x[4],x[5]},{x[6],x[7],x[8]},{x[9],x[10],x[11]}};
    double u=0;
    for(int i=0;i<n;i++){
        if(t[i]<u)return 2;
        while(t[i]-u>h){a=g.step(a,h);u+=h;}
        a=g.step(a,t[i]-u);u=t[i];
        double offset=0;
        Pair m=a;
        for(int j=0;j<4;j++){
            double derivative=dot(m.v,m.v)+dot(m.r,g.rate(m).v);
            if(derivative<1 || !std::isfinite(derivative))return 3;
            offset-=dot(m.r,m.v)/derivative;
            if(std::abs(offset)>.05)return 4;
            m=g.step(a,offset);
        }
        out[2*i]=offset;
        out[2*i+1]=m.R.z*si-m.R.y*co;
    }
    return 0;
}
