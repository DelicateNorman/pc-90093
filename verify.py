"""Rebuild inputs, verify every root and optionally reconstruct all exclusion proofs."""
from inputs import prepare,root,run,test,translate,swap,bits,rank
import graft
import sys
import os
import subprocess
from pathlib import Path
import signal
import resource

dims=(65,463,4824,52403)
total={"X":226204449,"Z":153783393}
modes={"X":3,"Z":4}
def key(v):
    return min(tuple(sorted(translate(v,-(q//16)))) for q in v)

def ledger(s,lines,halves,rows,word):
    test(len(lines)==57765 and lines[0]=="p 288 shift 2 stab rank 862","length or header")
    test(len(halves)==57755,"second enumeration size")
    j=5;count=0
    for g,c in enumerate(dims,4):
        test(lines[g-3]==f"polygons {g} {c}","header count")
        part=lines[j:j+c]
        table=set();calls=leaves=0
        for i,line in enumerate(part):
            test(line.startswith("job "),"job")
            h,n,a,b,d,*v=map(int,line.split()[1:])
            test(h==g and n==i and a>=b>=0 and d==0,"bad job totals")
            test(len(v)==len(set(v))==h and min(v)>=0 and max(v)<2304,"bad seed")
            for p in range(g):
                for q in range(p):
                    test(len(rows[v[p]]&rows[v[q]])==int(p-q in (1,g-1)),"polygon edges")
            table.add(key(v))
            calls+=a;leaves+=b
        other={tuple(r[1:]) for r in halves if r[0]==g}
        test(len(table)==c and table==other,"missing or extra polygon")
        if g==4:test(key(word[:4]) in table,"positive seed")
        j+=c
        test(lines[j]==f"done {g} {calls} {leaves} 0","group totals")
        j+=1;count+=calls
        print(s,g,c,"distinct seeds",calls,"calls")
    test(lines[j]==f"excluded through 26 cuts {modes[s]} calls {total[s]}" and count==total[s],"total")

def incidence(rows):
    h=[set() for _ in range(2304)]
    for r,row in enumerate(rows):
        for q in row:h[q].add(r)
    return h

def build(name,source=None,diagnose=False):
    if source is None:file=root/(name+".cpp")
    else:
        file=run/(name+".cpp");file.write_text(source)
    flags=["-O2","-fsanitize=undefined","-fno-sanitize-recover=all"] if diagnose else ["-O3","-march=native"]
    subprocess.run(["g++","-std=c++20","-fopenmp","-Wall","-Wextra",*flags,str(file),"-o",str(run/name)],check=True)

def endpoint(s,w):
    raw=(run/(s+"288.in")).read_bytes()+(" ".join(map(str,w))+"\n").encode()
    subprocess.run([str(run/"ep")],input=raw,check=True)


def orbit(h,w):
    sets={}
    for s,t in ("XZ","ZX"):
        a=[bits(translate(v,j)) for v in (w[s],list(map(swap,w[t]))) for j in range(144)]
        sets[s]=a
        r=list(map(bits,h[s]))
        test(rank(r+a)==862+286,"logical rank")
        words=set(a)|{v^u for v in a for u in r if (v&u).bit_count()==4}
        test(len(words)==432 and all(v.bit_count()==28 for v in words),"support count")
        print(s,"432 minimum supports, span dimension 286 modulo stabilizers")
    test(rank([sum(((u&v).bit_count()%2)<<i for i,v in enumerate(sets['Z'])) for u in sets["X"]])==284,"pairing rank")
    print("Logical cross pairing rank 284")

def auditargs(exe,s,step):
    return [str(run/exe),str(run/(s+"288.in")),str(root/(s+"26.txt")),str(modes[s]),str(step)]

def negative():
    # Corrupt the hints, never the checking logic. A parity cut formed
    # from the same check twice is even. Omitting every child at a pivot
    # without justification must also be rejected.
    code=graft.generate().replace("if(a.visits!=jobs[i].expected)abort();","")
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    for edit,bad in [
        ("if(row>=0)rowids[nextid++]=row;",
         "if(row>=0){rowids[nextid++]=row;rowids[nextid++]=row;}"),
        ("basepoint=choose;return expand(choose,lb,b,out);","basepoint=choose;(void)out;return 0;")]:
        test(code.count(edit)==1,"instrumentation")
        build("damaged",code.replace(edit,bad))
        # Exercise one known live root as well as the initial skipped ones.
        call=subprocess.run(auditargs("damaged","X",3),env=dict(os.environ,OMP_NUM_THREADS="1"))
        test(call.returncode==-signal.SIGABRT,"false proof accepted")
    print("Rejected both corrupted proof streams")


def main(mode):
    os.chdir(root)
    os.environ.setdefault("OMP_NUM_THREADS","8")
    h,words=prepare()
    orbit(h,words)
    if mode=="upper":return
    build("join")
    build("ep",Path('exhaust.cpp').read_text().split("int main(")[0]+
          Path('endpoint.inc').read_text(),True)
    if mode in ("full","all"):build("exhaust")
    if mode in ("audit","all"):build("audit",graft.generate())
    for s,t in ("XZ","ZX"):
        data=(run/(s+"288.in")).read_bytes()
        expected=(root/(s+"26.txt")).read_bytes()
        joined=subprocess.check_output([str(run/"join")],input=data)
        halves=[list(map(int,v.split())) for v in joined.decode().splitlines()]
        ledger(s,expected.decode().splitlines(),halves,incidence(h[t]),words[s])
        endpoint(s,words[s])
        if mode in ("full","all"):
            out=subprocess.check_output([str(run/"exhaust"),"26",str(modes[s])],input=data)
            test(out==expected,"rerun differs")
            print(s,"exhaustive log matched")
        if mode in ("audit","all"):
            out=subprocess.check_output(auditargs("audit",s,1))
            test(out==(root/("audit"+s+".txt")).read_bytes(),"cut audit differs")
            print(s,out.decode().strip())
    if mode in ("audit","all"):negative()
    print(mode,"OK")

if __name__=="__main__":
    if len(sys.argv)!=2 or sys.argv[1] not in ("upper","quick","audit","full","all"):
        raise SystemExit("usage: python3 -B verify.py upper|quick|audit|full|all")
    main(sys.argv[1])
