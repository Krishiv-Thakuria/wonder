"""One independent field video source. Only aggregate scores are published."""
import external_fetch as zen
zen.FILES['locusts']=(5787296,'locust_trajectory_data.zip','8ecf26d1a0c32dc35199ba18d30696e6')
if __name__=='__main__':
    zen.DATA.mkdir(exist_ok=True)
    zen.download('locusts')
