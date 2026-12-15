/* Differential solar acceleration and mutual attraction. km and seconds.
   Dormand-Prince 5(4) with adaptive step and endpoint clipping. */
#include <math.h>
#include <string.h>
static const double coeff[7][7] = {
    {0}, {1./5}, {3./40,9./40}, {44./45,-56./15,32./9},
    {19372./6561,-25360./2187,64448./6561,-212./729},
    {9017./3168,-355./33,46732./5247,49./176,-5103./18656},
    {35./384,0,500./1113,125./192,-2187./6784,11./84}
};
static const double fourth[7]={5179./57600,0,7571./16695,393./640,-92097./339200,187./2100,1./40};
static double sq(double x){ return x*x; }
static double invcube(double q){return 1./(q*sqrt(q));}
static int deriv(double *z,double *d,double mu){
    const double sun=1.32712440018e11;
    double a=0,b=0,c=0;
    for(int j=0;j<3;j++){
        a+=sq(z[j]); b+=sq(z[j]+z[j+6]); c+=sq(z[j+6]);
    }
    if(!(c>62500.)) return 1;
    a=-sun*invcube(a);b=-sun*invcube(b);c=-mu*invcube(c);
    for(int j=0;j<3;j++){
        d[j]=z[j+3]; d[j+6]=z[j+9]; d[j+3]=a*z[j];
        d[j+9]=(b-a)*z[j]+(b+c)*z[j+6];
    }
    return 0;
}
int integrate(double *state,double mu,double duration,double tol){
    double k[7][12], y[12],t=0.,h=duration/100.;
    for(int iteration=0;iteration<6000;iteration++){
        if(fabs(duration-t)<1.e-6)return 0;
        if(fabs(h)>fabs(duration-t))h=duration-t;
        double error=0;
        int encounter=0;
        for(int i=0;i<7;i++){
            for(int j=0;j<12;j++){
                double f=0;
                for(int l=0;l<i;l++)f+=coeff[i][l]*k[l][j];
                y[j]=state[j]+h*f;
            }
            if(deriv(y,k[i],mu)){encounter=1;break;}
        }
        if(encounter){h*=.2;if(fabs(h)<.001)return 1;continue;}
        for(int j=0;j<12;j++){
            double f=0;
            for(int i=0;i<7;i++)f+=(coeff[6][i]-fourth[i])*k[i][j];
            double floor_scale=(j%6<3)?1.:1.e-5;
            double err=fabs(h*f)/(tol*(floor_scale+fmax(fabs(y[j]),fabs(state[j]))));
            if(!isfinite(err))return 2;
            error=fmax(error,err);
        }
        if(error<=1.){memcpy(state,y,sizeof(y));t+=h;}
        h*=fmin(4.,fmax(.1,.88*pow(fmax(error,1.e-14),-.2)));
    }
    return 3;
}
