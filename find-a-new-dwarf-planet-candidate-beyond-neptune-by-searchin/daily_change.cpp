// Compare two snapshots as multisets of optical measurements, ignoring line
// numbers. Keep identical repeated records counted separately. No hash-only hits.
#include <vector>
#include <stdexcept>
#include <cstring>
#include <cstdio>
#include <cstdint>
#include <fcntl.h>
#include <sys/stat.h>
#include <sys/mman.h>
#include <unistd.h>
struct Row { unsigned char payload[44]; uint32_t line; };
static_assert(sizeof(Row)==48);
static uint64_t hashval(const Row &r){
    uint64_t h=14695981039346656037ull;
    for(auto v:r.payload)h=(h^v)*1099511628211ull;
    h^=h>>33;h*=0xff51afd7ed558ccdull;h^=h>>33;
    return h;
}
int main(int argc,char **argv){
    if(argc!=4)return 2;
    int fd=open(argv[1],O_RDONLY);
    struct stat st;
    if(fd<0 || fstat(fd,&st) || st.st_size%48)return 3;
    auto sz=st.st_size;
    auto old=static_cast<const Row*>(mmap(nullptr,sz,PROT_READ,MAP_PRIVATE,fd,0));
    if(old==MAP_FAILED)return 4;
    auto n=sz/48;
    if(n>20000000)return 5;
    size_t size=1;
    while(size<n*1.45)size*=2;
    std::vector<uint32_t> ix(size,0);
    std::vector<bool> seen(n,false);
    for(uint32_t k=0;k<n;++k){
        size_t j=hashval(old[k])&(size-1);
        while(ix[j])j=(j+1)&(size-1);
        ix[j]=k+1;
    }
    FILE *added=fopen(argv[2],"wb"),*removed=fopen(argv[3],"wb");
    if(!added||!removed)return 6;
    Row r;
    int same=0,extra=0;
    while(true){
        auto length=fread(&r,1,sizeof(r),stdin);
        if(!length)break;
        if(length!=sizeof(r))return 11;
        size_t j=hashval(r)&(size-1);
        while(ix[j]){
            uint32_t k=ix[j]-1;
            if(!seen[k]&&!memcmp(old[k].payload,r.payload,44)){
                seen[k]=true;
                break;
            }
            j=(j+1)&(size-1);
        }
        if(ix[j])++same;
        else{
            ++extra;
            if(fwrite(&r,sizeof(r),1,added)!=1)return 7;
        }
    }
    if(ferror(stdin))return 8;
    for(int k=0;k<n;++k)if(!seen[k]&&fwrite(old+k,sizeof(r),1,removed)!=1)return 9;
    if(fclose(added)||fclose(removed))return 10;
    printf("unchanged %d added %d removed %ld\n",same,extra,long(n-same));
    munmap((void*)old,sz);
    close(fd);
}
