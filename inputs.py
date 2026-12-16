"""Exact upstream input, original row numbering and certificates for PC-90093."""
from pathlib import Path
import json
from hashlib import sha256
from urllib.request import urlopen
from itertools import combinations
from collections import Counter
root=Path(__file__).resolve().parent
run=root/'run'
base="https://kasai.ict.eng.isct.ac.jp/pair_partition_cpm_css_codes_data/distance_records/apm_pp_additions_20260817/j3_l8_p288_2304_580_ge26/"
pins={
  "APM_PP_INPUT_2304_580.json":"9b8d0d4758cbfd8676108c65dff0bacee6ab0a627184bedcad03baa31ce7354c",
  "HX_ROWS_2304_580.json":"bc5ff133bdccb629283e444288c54dd27e4ced9443497080e1a01c7fadd3c82b",
  "HZ_ROWS_2304_580.json":"c82a646e300c07574cc9ed8772cdeade6d71930be3e0043dc9d650de78239577"
}
input_digests={
    "X":"76f2f96d6a05df2589caedba8d5917574b52245c399350fc75f516ae6fb43998",
    "Z":"a423df72978ea1db1140ed3ee4b9773732890bb090143025c64859831c99e5fa"
}
def test(ok,why):
    if not ok:raise ValueError(why)
def data():
    run.mkdir(exist_ok=True)
    for name,digest in pins.items():
        path=run/name
        if path.exists():b=path.read_bytes()
        else:
            with urlopen(base+name,timeout=30) as f:b=f.read()
        test(sha256(b).hexdigest()==digest,"wrong file: "+name)
        if not path.exists():path.write_bytes(b)
        yield json.loads(b)

def bits(w):
    return sum(1<<q for q in w)
def rank(rows):
    basis={}
    for v in rows:
        while v:
            i=v&-v
            if i in basis:v^=basis[i]
            else:basis[i]=v;break
    return len(basis)

def swap(q):
    u,j=divmod(q,8)
    a=143 if 1<=j<=4 else -1
    b=[1,31,175,148,148,164,164,1][j]
    return 8*((a*u+b)%288)+[7,2,1,4,3,6,5,0][j]

def translate(w,h):
    return [(q+16*h)%2304 for q in w]

def geometry(h):
    test(len(h)==864 and all(len(r)==8 and {q%8 for q in r}==set(range(8)) for r in h),"rows")
    for a in range(0,864,288):
        test(sorted(q for r in h[a:a+288] for q in r)==list(range(2304)),"partition")
    ss={frozenset(r) for r in h}
    test(len(ss)==864 and {frozenset(translate(r,1)) for r in h}==ss,"translation")
    # Tanner squares correspond to repeated pairs. For a Tanner hexagon
    # two sites on one check must have a common neighbor off that check.
    near=[set() for _ in range(2304)]
    for r in h:
        for x,y in combinations(r,2):
            test(y not in near[x],"square")
            near[x].add(y);near[y].add(x)
    for r in h:
        for x,y in combinations(r,2):
            test((near[x]&near[y]).issubset(r),"hexagon")
    test(rank(list(map(bits,h)))==862,"rank")
    return ss

def checkword(q,stab,h):
    test(len(q)==len(set(q))==28 and 0<=min(q)<=max(q)<2304,"support")
    v=set(q)
    test(all(not(len(v&r)%2) for r in h),"syndrome")
    test(rank([bits(r) for r in stab]+[bits(v)])==863,"logical")

def prepare():
    config,x,z=data()
    h={"X":x,"Z":z}
    rows={s:geometry(a) for s,a in h.items()}
    test(all(len(u&v)%2==0 for u in rows['X'] for v in rows['Z']),"CSS")
    test(all(swap(swap(q))==q for q in range(2304)),"involution")
    test({frozenset(map(swap,r)) for r in x}==rows['Z'],"swap")
    for s,sl,sh in (('X','aX','bX'),('Z','gZ','dZ')):
        a,b=config[sl],config[sh]
        for g in range(3):
            for t in range(288):
                r=h[s][288*g+t]
                test(all((a[g][q%8]*(q//8)+b[g][q%8])%288==t for q in r),"affine array")
    print("Both CSS ranks 862; k 580. Partitions, girths >=8, shift, exchange and affine rows OK.")
    out={}
    for s,t in ('XZ','ZX'):
        raw=("288 2\n"+"".join(" ".join(map(str,r))+"\n" for r in h[t]+h[s])).encode()
        test(sha256(raw).hexdigest()==input_digests[s],"search input")
        (run/(s+"288.in")).write_bytes(raw)
        a=(root/(s+"28.txt")).read_text().splitlines()[-1]
        test(a.startswith("logical 28:"),"witness file")
        q=list(map(int,a.split(":")[1].split()))
        checkword(q,rows[s],rows[t])
        for v in [q[:-1],q[1:]+[q[1]],q[1:]+[2304],q[1:]+[q[0]+1]]:
            try:checkword(v,rows[s],rows[t])
            except ValueError:continue
            raise ValueError("damaged witness accepted")
        out[s]=q
        print(s,"weight 28; rank 863; four corruptions rejected:",*sorted(q))
    return h,out

if __name__=="__main__":prepare()
