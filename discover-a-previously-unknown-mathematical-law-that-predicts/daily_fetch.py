"""Fetch the separate duck archive for the last daily persistence check."""
import external_fetch as zen
zen.FILES['ducks']=(16940654,'250823_LNU_dabbling_ducks_hourly.csv','1972d0ef08b83c2b88a169ba07bb48b3')

if __name__=='__main__':
    zen.DATA.mkdir(exist_ok=True)
    zen.download('ducks')
