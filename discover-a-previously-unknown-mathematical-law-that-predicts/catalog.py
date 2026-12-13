"""Build a study split using only release metadata. Run once before model fitting."""
import csv
import json
import random
import zipfile
from pathlib import Path

def make(table, index):
    info = json.loads(Path(table).read_text().split('=',1)[1].strip().rstrip(';'))['studies']
    groups = []
    for rec in info:
        name = rec['id']
        keys = {'author:'+name.split('_')[0], 'species:'+' '.join(rec['scientificName'].split()[:2]).lower()}
        if rec.get('doi'):
            keys.add('doi:'+rec['doi'].lower())
        ids = [name]
        for k, members in groups.copy():
            if keys & k:
                groups.remove((k, members))
                keys |= k
                ids.extend(members)
        groups.append((keys, ids))
    # Greedily balance the number of tables. The study used to inspect the
    # raw header (Acácio) stays in development, along with all white storks.
    rng = random.Random(413)
    rng.shuffle(groups)
    folds = ['dev','test','reserve']
    n = {k:0 for k in folds}
    parts = {}
    for _, ids in sorted(groups, key=lambda g: -len(g[1])):
        fold = 'dev' if 'acacio_967b7813' in ids else min(folds,key=n.get)
        n[fold] += len(ids)
        for i in ids:
            parts[i]=(fold, min(ids))
    fields = 'id split cluster species common group credit doi fixes offset size crc'.split()
    with zipfile.ZipFile(index) as archive, open('studies.csv','w') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow(fields)
        for row in sorted(info,key=lambda r:r['id']):
            name = row['id']
            entry = archive.getinfo(f'studies/{name}/trajectories.csv')
            assert entry.compress_type == zipfile.ZIP_STORED
            writer.writerow([name,*parts[name],row['scientificName'],row['commonName'],row['group'],
                             row['credit'],row.get('doi'),row['gpsPoints'],entry.header_offset,
                             entry.file_size,f'{entry.CRC:08x}'])

if __name__=='__main__':
    import sys
    make(*sys.argv[1:])
