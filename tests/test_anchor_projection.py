"""Independent byte-level fixtures for transitive rooted ancestry, no encoder assumptions."""
import argparse, csv, json, random, subprocess, tempfile, sys
from pathlib import Path

sys.dont_write_bytecode = True
from test_carrier_sketch import oracle

def vint(x):
    out=bytearray()
    while x>=128:
        out.append((x&127)|128);x>>=7
    out.append(x);return bytes(out)

def zig(x): return 2*x if x>=0 else -2*x-1

def zstd_raw(data):
    assert len(data)<256
    return bytes.fromhex("28b52ffd20")+bytes([len(data)])+((len(data)<<3)|1).to_bytes(3,"little")+data

def archive(path, records, cap=1000):
    """Specify literal strings, source arena offsets, edit positions/codes, tandem periods."""
    ops,lens,offs,counts,gaps,alts,periods=map(bytearray,[b""]*7)
    lit="";fwd=rev=0
    for rec in records:
        for op, arg, n, edits in rec:
            ops.append(op);lens.extend(vint(n))
            if op==0:lit+=arg
            elif op==5:periods.extend(vint(arg))
            else:
                if op in (1,3):offs.extend(vint(zig(arg-fwd)));fwd=arg+n
                else:offs.extend(vint(zig(arg+n-rev)));rev=arg
                if op in (3,4):
                    counts.extend(vint(len(edits)));last=-1
                    for p,c in edits:gaps.extend(vint(p-last-1));alts.append(c);last=p
        ops.append(6)
    packed=bytearray((len(lit)+3)//4)
    for i,c in enumerate(lit):packed[i//4]|="ACGT".index(c if c in "ACGT" else "A")<<(2*(i%4))
    exceptions=[(i,c) for i,c in enumerate(lit) if c not in "ACGT"]
    exc=bytearray(vint(len(exceptions)));last=-1
    for i,c in exceptions:
        exc.extend(vint(i-last-1));exc.append(ord(c));last=i
    z=zstd_raw(alts)
    streams=[ops,lens,offs,counts,gaps,exc,periods,b""]
    path.write_bytes(b"GNC\0\1"+b"".join(vint(v) for v in [len(records),len(lit),len(alts),cap,1])+b"\x03\x00"+vint(len(packed))+vint(len(z))+
        b"".join(vint(len(x))*2+b"\0" for x in streams)+packed+z+b"".join(streams))

def test(binary):
    def run(*a):return subprocess.check_output([binary,*map(str,a)],text=True)
    def js(*a):return json.loads(run(*a))
    def matrix(path):return [r[1:] for r in list(csv.reader(path.open(),delimiter="\t"))[1:]]
    def rc(s):return s.translate(str.maketrans("ACGT","TGCA"))[::-1]
    def mutate(s,edits):
        l=list(s)
        for p,c in edits:l[p]="ACGT"["ACGT".index(l[p])^[2,1,3][c]]
        return "".join(l)
    with tempfile.TemporaryDirectory() as td:
        w=Path(td);a=w/"ancestry.gnc";o=w/"out.tsv";f=w/"decode.fa"
        root="ACGTGCAATTCG"
        e1=[(3,0),(8,1)];e2=[(3,0),(8,2)]
        one=mutate(root,e1);two=mutate(one,e2)
        three=rc(two);ed3=[(0,1)];three=mutate(three,ed3)
        normalized=[root,one,two,rc(three)]
        archive(a,[[(0,root,len(root),[])],[(3,0,12,e1)],[(3,12,12,e2)],[(4,24,12,ed3)]])
        run("d",a,f)
        assert f.read_text().splitlines()[1::2]==[root,one,two,three]
        c=js("coverage",a,"--out",o)
        assert c["callable_bp"]==12 and c["sample_unique_bp"]==[12]*4
        expected=[[sum(x!=y for x,y in zip(s,t)) for t in normalized] for s in normalized]
        assert js("dist",a,"--out",o)["callable_bp"]==12
        assert [[int(x) for x in r] for r in matrix(o)]==expected
        js("ani",a,"--out",o)
        assert all(abs(float(v)-100*(1-d/12))<.0001 for row,ds in zip(matrix(o),expected) for v,d in zip(row,ds))
        assert js("sfs",a)["segregating_sites"]==3
        assert js("fst",a,"--pop1","0,1","--pop2","2,3")["callable_bp"]==12
        assert js("ld",a)["callable_bp"]==12
        assert js("markers",a,"--group","0,1")["callable_bp"]==12
        assert js("gwas",a,"--cases","0,1","--controls","2,3")["callable_bp"]==12
        # Root cap skips first operation (8 bytes), admits next four. Copy root
        # coordinates 8..12 and tandem repeats the last coordinate. Duplicate
        # position 11 and missing 0..7 must not be interpreted as REF.
        b=w/"cap.gnc"
        archive(b,[[(0,root[:8],8,[]),(0,root[8:],4,[])],
                   [(1,0,4,[]),(5,1,2,[])],[(1,0,4,[])]],cap=6)
        c=js("coverage",b,"--out",o)
        assert c["sample_unique_bp"]==[12,3,4] and c["callable_bp"]==3
        assert o.read_text()=="start\tend\n8\t11\n"
        js("paf",b,"--min-len",1,"--out",o)
        assert all(r.split("\t")[7:9]==["8","12"] and r.split("\t")[11]=="255" for r in o.read_text().splitlines())
        # No shared ancestry: null identity, unknown matrix, no synthetic clusters.
        z=w/"none.gnc"
        archive(z,[[(0,root,12,[])],[(0,"CCCCC",5,[])]])
        assert js("coverage",z)["callable_bp"]==0
        assert js("ani",z,"--out",o)["mean_ani_pct"] is None
        m_z = matrix(o)
        assert m_z[0][1]=="NA" and m_z[1][0]=="NA" and m_z[1][1]=="NA"
        assert js("ani",z,"--legacy-projection")["mean_ani_pct"]==100
        assert js("dist",z)["mean_distance"] is None
        assert js("sfs",z)["callable_bp"]==0
        assert js("regions",z,"--type","conserved","--min-len",1,"--out",o)["num_regions"]==0
        assert js("cluster",z,"--threshold",10)["has_callable_core"] is False
        # A divergent fragment with separated exact seeds and mixed case.
        rng = random.Random(507)
        root = "".join(rng.choices("ACGT", k=12000))
        fragment = root[300:9500]
        changes = [(i, rng.randrange(3)) for i in range(0, len(fragment), 3)
                   if not 200 <= i < 245 and not 8800 <= i < 8845]
        sample = mutate(fragment, changes)
        for strand, query in ((1, sample), (-1, rc(sample))):
            query = query[:80].lower() + query[80:]
            f.write_bytes(f">a\r\n{root}\r\n>b\r\n{query}".encode())
            run("pack", "--index", f, a)
            out = w / str(strand)
            run("unpack", a, out)
            assert (out / f.name).read_bytes() == f.read_bytes()
            info = js("coverage", "--zero-decode", a, "--provenance", o)
            assert info["callable_bp"] == len(fragment)
            with o.open() as stream:
                for piece in csv.DictReader(stream, delimiter="\t"):
                    if piece["record_idx"] != "1":
                        continue
                    lo = int(piece["out_start"])
                    assert int(piece["root_first"]) == (300 + lo if strand == 1 else 9499 - lo)
                    assert int(piece["strand"]) == strand
            assert js("dist", "--zero-decode", a, "--out", o)["callable_bp"] == len(fragment)
            assert int(matrix(o)[0][1]) == len(changes)
            # Force the dense extension and compare both indexed consumers
            # with the original input, including unaligned random starts.
            with a.open("rb") as stream:
                def skip_length():
                    while stream.read(1)[0] >= 128:
                        pass
                stream.seek(9)  # v1 header, no required features, CRC flag
                skip_length()
                assert stream.read(1) == b"\x05"
                skip_length()
                assert stream.read(1) == b"\x04"
            windows = [(0, len(query)), (127, 651), (778, 779), (8950, 9001)]
            for lo in random.Random(159).sample(range(len(query)), 64):
                windows.append((lo, min(lo + 173, len(query))))
            regions = [f"b:{lo + 1}-{hi}" for lo, hi in windows]
            result = run("faidx", "--zero-decode", a, *regions)
            pieces = ["".join(r.splitlines()[1:]) for r in result.split(">")[1:]]
            assert pieces == [query[lo:hi].upper() for lo, hi in windows]
            doc = js("sketch", "--zero-decode", a, "-k", "21", "-s", "127")
            assert doc["zero_sequence_decode"]
            assert [r["hashes"] for r in doc["sketches"]] == [oracle(s, 21, 127) for s in (root, query.upper())]
        # Two unrelated gap boundaries, a shifted start and reversed orientation.
        # Check the reported *coordinates* against labels, including inserted bases.
        rng = random.Random(901)
        parent = "".join(rng.choices("ACGT", k=46000))
        seq = mutate(parent, [(i, rng.randrange(3)) for i in rng.sample(range(len(parent)), 10580)])
        gap = "".join(rng.choices("ACGT", k=423))
        sample2 = seq[211:15171] + gap + seq[15500:28800] + seq[29160:45000]
        labels = list(range(211, 15171)) + [None] * len(gap) + list(range(15500, 28800)) + list(range(29160, 45000))
        for strand in (1, -1):
            query = sample2 if strand > 0 else rc(sample2)
            f.write_bytes(f">a\r\n{parent}\r\n>b\r\n{query}".encode())
            run("pack", "--index", f, a)
            out = w / f"gapped-{strand}"
            run("unpack", a, out)
            assert (out / f.name).read_bytes() == f.read_bytes()
            info = js("coverage", "--zero-decode", a, "--provenance", o)
            assert info["callable_bp"] > .90 * len(query)
            expected = labels[::strand]
            with o.open() as stream:
                for piece in csv.DictReader(stream, delimiter="\t"):
                    if piece["record_idx"] != "1" or piece["root_first"] == "NA":
                        continue
                    assert int(piece["strand"]) == strand
                    lo, hi = int(piece["out_start"]), int(piece["out_end"])
                    start = int(piece["root_first"])
                    assert all(expected[j] == start + strand * (j - lo) for j in range(lo, hi))
            result = run("faidx", "--zero-decode", a, f"b:1-{len(query)}")
            assert "".join(result.splitlines()[1:]) == query
        # Exact islands alone cannot license an unrelated middle.
        unrelated = "".join(rng.choices("ACGT", k=8000))
        f.write_text(f">a\n{root}\n>b\n{sample[:500]}{unrelated}{sample[-500:]}\n")
        run("pack", "--index", f, a)
        js("coverage", "--zero-decode", a, "--provenance", o)
        with o.open() as stream:
            for piece in csv.DictReader(stream, delimiter="\t"):
                if piece["record_idx"] == "1" and int(piece["out_start"]) < 8500 and int(piece["out_end"]) > 500:
                    assert piece["root_first"] == "NA"
    print("Root provenance oracle passed: transitive edits, reversion, RC, partial arena, tandem duplicate, empty core.")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--bin",required=True);test(str(Path(p.parse_args().bin).resolve()))
