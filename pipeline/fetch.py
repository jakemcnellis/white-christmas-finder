# fetch selected grib messages by idx byte range
import sys, re, urllib.request, os
def get(url): return urllib.request.urlopen(url, timeout=120).read()
def fetch(url, patterns, out):
    idx = get(url + '.idx').decode().strip().split('\n')
    offs = [int(l.split(':')[1]) for l in idx]
    data = b''; got=[]
    for i,l in enumerate(idx):
        body = ':'.join(l.split(':')[2:])
        for p in patterns:
            if re.search(p, body):
                end = offs[i+1]-1 if i+1 < len(offs) else ''
                req = urllib.request.Request(url, headers={'Range': f'bytes={offs[i]}-{end}'})
                data += urllib.request.urlopen(req, timeout=300).read(); got.append(body); break
    open(out,'wb').write(data)
    return got
if __name__=='__main__':
    url, out = sys.argv[1], sys.argv[2]
    for g in fetch(url, sys.argv[3:], out): print(' ', g)
