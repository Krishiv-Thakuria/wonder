// Hold the recent motion fixed as a noisy constraint. Match two earlier
// positions on arbitrary dates, allowing curvature and radial perspective.
#include "parallax3.cpp"
extern "C" int older(const Obs* p,int n,const Rate* slope,const char* file,
                     count_t* cnt,double lo,double hi,double maxerr,double spread){
    FILE* out=fopen(file,"w");
    if(!out)return 1;
    fprintf(out,"i,j,k,g,w,rel,loss,margin\n");
    const auto &a=p[0]; // recent. Prior observations in ascending time order.
    double bound=1.12*vesc*hi*sqrt(hi);
    for(int k=1;k<n;k++){
        const auto &c=p[k];
        double T=c.t-a.t;
        XY dx=c.h-a.h,dq=c.b()-a.b();
        double ref=clamp(-dot(dx,dq)/max(1.,size2(dq)),lo,hi);
        if(mag(dx+dq*ref)>abs(T)*bound*(A+mag(c.h))+4.)continue;
        double vlimit=hi;
        for(int iter=0;iter<2;iter++){
            XY h=dx*(1./T)-slope->u*24.;
            XY l=dq*(1./T)-(slope->obs-a.h*slope->dz)+slope->u*(24*a.oz);
            double pad=24.*maxerr+1.2*mag(dx)*bound+0.03*mag(dx)/abs(T);
            vlimit=min(vlimit,(-dot(h,l)+pad*mag(l))/max(1.,size2(l)));
        }
        if(vlimit<lo)continue;
        double vbound=1.16*vesc*vlimit*sqrt(vlimit);
        cnt[0]++;
        for(int j=k+1;j<n;j++){
            auto &b=p[j];
            double t=b.t-a.t;
            if(t-T<.50||abs(b.m-c.m)>spread)continue;
            cnt[1]++;
            XY dr=b.h-a.h-dx*(t/T),ds=b.b()-a.b()-dq*(t/T);
            double s2=size2(ds);
            double g=clamp(-dot(dr,ds)/max(1.,s2),lo,vlimit);
            double dist=mag(b.h-c.h);
            double acc=.00029631*vlimit*vlimit*vlimit*T*T;
            double tol=2.+vbound*abs(t)*dist+acc*(dist+(1.-t/T)*(mag(dx)+vlimit*mag(dq)));
            if(size2(dr+ds*g)>tol*tol)continue;
            cnt[2]++;
            double w=0,rel=0,dev=0;
            bool ok=true;
            XY vel{};
            for(int iter=0;iter<6;iter++){
                auto end=fg(T,g,w);
                auto m=residual(a,b,c,g,w,end);
                double bb=size2(m.b),bc=dot(m.b,m.c),cc=size2(m.c);
                double ab=dot(m.a,m.b),ac=dot(m.a,m.c);
                double vmax=vesc*g*sqrt(g);
                cc+=.09*.09/(vmax*vmax);
                double det=bb*cc-bc*bc;
                if(det<=0.){ok=false;break;}
                g=(ac*bc-ab*cc)/det;
                w=(-ac-bc*g)/cc;
                if(g<.85*lo||g>1.2*vlimit||abs(w)>2.2*vbound){ok=false;break;}
                dev=mag(m.a+m.b*g+m.c*w);
                vel=(dx*end.f+(c.b()-a.b()*end.f)*g)*(1./end.g)+c.h*w;
                rel=(size2(vel)/(A*A)+w*w)/(vesc*vesc*g*g*g);
            }
            if(!ok||rel>1.15||g<lo||g>hi||dev>.8)continue;
            cnt[3]++;
            XY h=a.h+a.b()*g;
            double chi=cost(a,*slope,0.,h,vel,g,w);
            if(chi>16.)continue;
            cnt[4]++;
            fprintf(out,"0,%d,%d,%.15g,%.15g,%.7g,%.7g,%.7g\n",j,k,g,w,sqrt(rel),chi,dev);
            if(cnt[4]>=250000){fclose(out);return 2;}
        }
    }
    fclose(out);
    return 0;
}
