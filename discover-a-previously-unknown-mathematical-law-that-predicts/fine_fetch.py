"""Additional high-resolution stress tests. Read ZIP members in memory."""
import sys
import external_fetch as zen

FILES={
 'boar':(4989867,'SubAdults_Boars.csv','ee36229265e5abdef00ff864d3b99b6a'),
 'pigeons':(5010830,'GPS_tracks.zip','8c8e95641182363ea7ad6d0a9a50a3b1'),
 'pigeon_notes':(5010830,'README_for_GPS_tracks.txt','8d5353315cdb4b5608cdf99634dee34a'),
 'soaring':(12607008,'dataset.zip','2abbb4dcbcc26a170c20f576df7f6a02')
}
zen.FILES.update(FILES)
if __name__=='__main__':
    zen.DATA.mkdir(exist_ok=True)
    for key in sys.argv[1:] or FILES:
        zen.download(key)
