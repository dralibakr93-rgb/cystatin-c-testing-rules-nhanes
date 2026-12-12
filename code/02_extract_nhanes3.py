# Extract needed NHANES III variables from fixed-width .dat files using the CDC SAS layouts.
import re, sys, csv
raw = sys.argv[1]; out = sys.argv[2]
want = {
 'lab': ['SEQN','DMARETHN','DMARACER','HSSEX','HSAGEIR','SDPPSU6','SDPSTRA6','WTPFEX6','CEP','URP','UBP','GHP','SGP','CRP','PHPFAST','TCP'],
 'exam': ['SEQN','BMPBMI','BMPHT','BMPWT','PEPMNK1R','PEPMNK5R','MAPF12R','MXPAXTMR'],
 'adult': ['SEQN','HAE2','HAE5A','HAD1','HAD3','HAD4','HAD6','HAD10','HAF10','HAC1C','HAC1D','HAR1','HAR3','HFA8R'],
}
def layout(f):
    t = open(f, errors='ignore').read()
    blk = t[t.upper().index('INPUT'):]
    blk = blk[:blk.index(';')]
    pos = {}
    for m in re.finditer(r'(\w+)\s+(\d+)(?:-(\d+))?', blk):
        v, a, b = m.group(1), int(m.group(2)), int(m.group(3) or m.group(2))
        pos[v.upper()] = (a, b)
    return pos
data = {}
for fn, vars_ in want.items():
    pos = layout(f'{raw}/{fn}.sas')
    with open(f'{raw}/{fn}.dat', errors='ignore') as fh, open(f'{out}/n3_{fn}.csv', 'w', newline='') as fo:
        w = csv.writer(fo); w.writerow(vars_)
        for line in fh:
            w.writerow([line[pos[v][0]-1:pos[v][1]].strip() for v in vars_])
    print(fn, 'done', {v: pos[v] for v in vars_})
