"""Check exact duplicate handling, row numbering and truncated input."""
from daily_change import *
import tempfile

def test():
    with tempfile.TemporaryDirectory() as tmp:
        w=Path(tmp)
        cmd=[w/'compare',w/'before',w/'added',w/'removed']
        subprocess.run(['c++','-std=c++17','-O3','daily_change.cpp','-o',cmd[0]],check=True)
        a=np.zeros(5,dtype=dtype)
        a['mjd']=[59000,59001,59001,59003,59004]
        a['line']=np.arange(1,6)
        a.tofile(cmd[1])
        b=a[[0,0,1,3,4]].copy()
        b['line']+=99
        b['band'][-1]=b'r'
        final=subprocess.run(cmd,input=b.tobytes(),check=True,capture_output=True)
        assert final.stdout.strip()==b'unchanged 3 added 2 removed 2'
        assert cmd[2].read_bytes()==b[[1,4]].tobytes()
        assert cmd[3].read_bytes()==a[[2,4]].tobytes()
        assert subprocess.run(cmd,input=b.tobytes()[:-1]).returncode==11
        print('duplicate counts, reordered line numbers, changed band and short input checked')


if __name__=='__main__':test()
