from prism import *
if __name__=='__main__':
    for n,base in [('2002XV93','jw04627004001_02101'),('2013LU28','jw04627005001_03101')]:
        for i in range(1,5):download((n,f'{base}_0000{i}_nrs1'))
