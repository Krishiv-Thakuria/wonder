// Cheap first pass for the two-short-visit experiment. Inputs are the two
// endpoint lists projected around the middle visit. Each row contains
// h_x,h_y,h_x/dt,h_y/dt,(A_x-l_x)/dt,(A_y-l_y)/dt,mag.
// Recalculate all accepted pairs with the Python orbit filter.
#include <algorithm>
#include <cmath>
#include <cstdint>

extern "C" int64_t screen(const double *left, const double *right,
                          int64_t n, int64_t m, double mag, double limit,
                          double mu, int64_t *out, int64_t capacity) {
    int64_t count=0;
    for (int64_t i=0; i<n; ++i) {
        const double *a=left+7*i;
        for (int64_t k=0; k<m; ++k) {
            const double *b=right+7*k;
            if (std::abs(a[6]-b[6])>=1.65) continue;
            const double dx=a[0]-b[0], dy=a[1]-b[1];
            const double lx=a[2]-b[2], ly=a[3]-b[3];
            const double rx=b[4]-a[4], ry=b[5]-a[5];
            const double det=lx*dy-ly*dx;
            const double dz=rx*dy-ry*dx;
            if (std::abs(dz)<24*std::abs(det) || std::abs(dz)>440*std::abs(det)) continue;
            const double dv=lx*ry-ly*rx;
            if (std::abs(dv)>.012*std::abs(det)) continue;
            const double z=dz/det;
            if (!(z>24 && z<440)) continue;
            const double vz=dv/det;
            const double vx=a[4]+a[2]*z+a[0]*vz;
            const double vy=a[5]+a[3]*z+a[1]*vz;
            if ((vx*vx+vy*vy+vz*vz)*z>=2.00001*mu) continue;
            double mid=std::clamp(mag,std::min(a[6],b[6]),std::max(a[6],b[6]));
            if (mid-10*std::log10(z)>limit+.75) continue;
            if (count>=capacity) return -1;
            out[count++]=i*m+k;
        }
    }
    return count;
}
