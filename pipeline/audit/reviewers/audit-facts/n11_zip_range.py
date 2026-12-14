# Fetch single members of a remote zip by HTTP range (central directory parsed from a local tail copy).
import struct, sys, zlib, subprocess
url, tail, total, outdir = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
want = sys.argv[5:]
b = open(tail, 'rb').read(); i = 0
while True:
    i = b.find(b'PK\x01\x02', i)
    if i < 0: break
    method = struct.unpack('<H', b[i+10:i+12])[0]; csize, usize = struct.unpack('<II', b[i+20:i+28])
    fnl, exl, cml = struct.unpack('<HHH', b[i+28:i+34]); off = struct.unpack('<I', b[i+42:i+46])[0]
    name = b[i+46:i+46+fnl].decode()
    if name in want:
        rng = '%d-%d' % (off, off + 30 + fnl + 1024 + csize)
        data = subprocess.run(['curl', '-s', '--max-time', '120', '-r', rng, url], capture_output=True, check=True).stdout
        assert data[:4] == b'PK\x03\x04'
        lfn, lex = struct.unpack('<HH', data[26:30]); body = data[30+lfn+lex:30+lfn+lex+csize]
        out = zlib.decompress(body, -15) if method == 8 else body
        assert len(out) == usize, (len(out), usize)
        open(outdir + '/' + name, 'wb').write(out); print('got', name, usize)
    i += 4
