"""PS1 search toward lower Galactic latitude and farther from the ecliptic."""
import pan_fields
from pan_fields import vec,AS,np,argparse
from sky import EQ2ECL,lonlat,norm

original=pan_fields.fields


def fields(radius=.65):
    a=original(radius)
    pole=vec(192.85948,27.12825)
    for k in range(80):
        for lat in [13.,-14.,33.,-34.,6.,-6.]:
            v=vec((216.19+31.*lat+k*137.508)%360.,lat)@EQ2ECL
            ra,dec=lonlat(v)
            if dec< -24 or dec>61:continue
            b=abs(np.rad2deg(np.arcsin(pole@v)))
            if b<9 or (abs(lat)<20 and b>38):continue
            if min(AS*norm(v-vec(*np.array(a).T[:2])))<2.*3600:continue
            a.append((round(float(ra),6),round(float(dec),6),.46 if b<17 else radius))
    return a


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--extra',type=int,default=86)
    first=len(original())
    pan_fields.fields=fields
    pan_fields.run(first,first+p.parse_args().extra,.65,40.)
