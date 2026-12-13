// Read MPC80 optical rows on stdin, stream fixed-sized records to numpy.
// The ITF is sorted by temporary name, but the names are reused.
#include <cstdio>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
struct Row {
    double mjd, ra, dec;
    float mag;
    char name[12], code[3], band;
    uint32_t line;
};
static_assert(sizeof(Row)==48, "unexpected alignment");

double field(const char* s,int n){
    char b[16]={};
    memcpy(b,s,n);
    char *end;
    double v=strtod(b,&end);
    return end==b ? NAN : v;
}
int main(){
    char s[1024];
    uint32_t i=0,used=0;
    while(fgets(s,sizeof(s),stdin)){
        ++i;
        if(strlen(s)<80 || strchr("srvR",s[14]) || s[15]<'1' || s[15]>'2') continue;
        int year=int(field(s+15,4)), month=int(field(s+20,2));
        double day=field(s+23,9);
        if(!(year>=1900 && year<=2099 && month>=1 && month<=12 && day>=1 && day<32)) continue;
        int a=(14-month)/12,y=year+4800-a,m=month+12*a-3;
        Row r{};
        r.mjd=day+(153*m+2)/5+365*y+y/4-y/100+y/400-32045-2400001;
        r.ra=15*(field(s+32,2)+field(s+35,2)/60+field(s+38,6)/3600);
        r.dec=(s[44]=='-'?-1:1)*(field(s+45,2)+field(s+48,2)/60+field(s+51,5)/3600);
        if(!(r.ra>=0 && r.ra<=360 && fabs(r.dec)<=90)) continue;
        r.mag=field(s+65,5);
        memcpy(r.name,s,12);
        memcpy(r.code,s+77,3);
        r.band=s[70];
        r.line=i;
        if(fwrite(&r,sizeof(r),1,stdout)!=1) return 1;
        ++used;
    }
    fprintf(stderr,"%u / %u usable optical records\n",used,i);
    return ferror(stdin)||fflush(stdout);
}
