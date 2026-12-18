"""Cross-mode query, identifiers, full symbolic mapping, coverage/undefinedness oracles."""
import argparse,csv,json,random,subprocess,tempfile
from pathlib import Path
from test_anchor_projection import archive

ALPH="ACGTRYSWKMBDHVNU"
MASK=dict(zip(ALPH,[1,2,4,8,5,10,6,9,12,3,14,13,11,7,15,8]))
COMP=str.maketrans("ACGTRYSWKMBDHVNU","TGCAYRSWMKVHDBNA")

def test(binary):
    def run(*a):return subprocess.check_output([binary,*map(str,a)],text=True)
    def js(*a):return json.loads(run(*a))
    def fail(*a):
        p=subprocess.run([binary,*map(str,a)],capture_output=True,text=True)
        assert p.returncode!=0,(a,p.stdout,p.stderr)
    rng=random.Random(632710)
    pairs=0
    with tempfile.TemporaryDirectory() as td:
        w=Path(td);f=w/"panel.fa";a=w/"panel.gnc";b=w/"structural.gnc";out=w/"out.tsv";q=w/"queries.fa"
        def write(seq,path=f,headers=None):
            path.write_text("".join(f">{headers[i] if headers else 'r'+str(i)}\n{s}\n" for i,s in enumerate(seq)))
        # Every IUPAC symbol, unsupported symbol, mixed case, and d=0..2
        # at invariant and variant columns; includes a group with >64 carriers.
        root="".join(rng.choices("ACGTN",k=72))
        rows=[root]+["".join(rng.choice("ACGTN") if rng.random()<.3 else ch for ch in root) for _ in range(66)]
        write(rows);run("c","--aligned",f,a);run("c","--no-panel",f,b)
        pats=list(ALPH)+["?", "r","ANT","NRY","ACGT","TT","W?N",root[:9],root]
        def match(x,y,pol):
            return x==y if pol=="literal" else bool(MASK.get(x,0)&MASK.get(y,0))
        def oracle(pat,d,pol):
            p=pat.upper()
            return {(i,j) for i,s in enumerate(rows) for j in range(len(s)-len(p)+1)
                    if sum(not match(x,y,pol) for x,y in zip(s[j:j+len(p)],p))<=d}
        for pol in ["literal","iupac"]:
            for d in range(3):
                for pat in pats:
                    expect=oracle(pat,d,pol)
                    aa=js("search",a,pat,"-d",d,"--search-policy",pol,"--max-hits",100000)
                    bb=js("search",b,pat,"-d",d,"--search-policy",pol,"--max-hits",100000)
                    assert {(r,h["pos"]) for h in aa["hits"] for r in h["samples"]}==expect,(pat,d,pol)
                    assert {(h["rec"],h["pos"]) for h in bb["hits"]}==expect
                    pairs+=1
                # Both strands, multi-query and mode-1 qbench must use the same search contract.
                multi=js("search",a,"RNY","ACGU","--rc","--search-policy",pol,"-d",d)
                multi_b=js("search",b,"RNY","ACGU","--rc","--search-policy",pol,"-d",d)
                assert multi["results"]==multi_b["results"]
                write(["RNY","ACGU"],q)
                assert js("qbench",a,q,d,"--search-policy",pol)["total_occ"]==js("qbench",b,q,d,"--search-policy",pol)["total_occ"]
                x=js("pcr",a,"RN","CY","-d",d,"--max-len",15,"--search-policy",pol)
                y=js("pcr",b,"RN","CY","-d",d,"--max-len",15,"--search-policy",pol)
                assert (x["total_amplicons"],x["samples_amplified"])==(y["total_amplicons"],y["samples_amplified"])
        # Exact originally reported false positive.
        write(["AAAA","ANAA"]);run("c","--aligned",f,a)
        assert js("search",a,"R")["total_occurrences"]==0
        # no observations in compare: all empty and mixed empty/nonempty.
        write(["N"*100]*2);run("c","--aligned",f,a)
        write(["A"*100]*2);run("c","--aligned",f,b)
        for right in [a,b]:
            z=js("compare",a,right,"--out",out)
            assert z["valid_pairs"]==0 and z["undefined_pairs"]==4 and z["mean_jaccard"] is None and z["max_jaccard"] is None and z["mean_est_ani_pct"] is None
            assert all(x["defined"]=="0" and x["jaccard"]=="NA" for x in csv.DictReader(out.open(),delimiter="\t"))
        # Subset preserves asserted alignment; append requires explicit assertion.
        root="".join(rng.choices("ACGT",k=30000));s=list(root);s[100]="C" if s[100]!="C" else "A";s="".join(s)
        write([root,s,root]);run("c","--aligned",f,a)
        run("subset",a,"@0,@1",b)
        assert js("verify",b)["alignment_status"]=="user_asserted_msa"
        assert js("ani",b)["valid_pairs"]==1
        write([root]);run("append",a,f,b,"--aligned")
        assert js("verify",b)["alignment_status"]=="user_asserted_msa"
        run("append",a,f,b);assert js("verify",b)["alignment_status"]!="user_asserted_msa"
        # Unverified panels: PAF/GFA require opt-in; verified ones work.
        write([root,s]);run("c",f,b)
        assert js("verify",b)["alignment_status"]=="positional_unverified"
        for op in ["paf","gfa"]:
            fail(op,b)
            run(op,b,"--allow-unverified-alignment","--out",out)
        # Native labels with collisions, quotes/control characters and reserved aliases.
        write([root]*6,headers=["x","x","x_1",'a"b',"a_b","@0"])
        files=w/"files.txt";files.write_text(str(f)+"\n")
        run("cf","-I",files,a)
        sk=js("sketch",a,"-s",2)
        names=[z["sample"] for z in sk["sketches"]]
        assert len(set(names))==6 and names[0]=="x" and names[2]=="x_1"
        assert all(z["record_idx"]==i for i,z in enumerate(sk["sketches"]))
        assert run("slice",a,"@1").splitlines()[0]==">"+names[1]
        js("dist",a,"--out",out)
        assert len(set(out.read_text().splitlines()[0].split("\t")[1:]))==6
        run("df",a,w/"native_out")
        assert (w/"native_out"/f.name).read_bytes()==f.read_bytes()
        # A containment override is not a tree gate.
        write([root,root[:100]]);run("c","--no-panel",f,a)
        assert js("tree",a,"--out",out)["tree_method"]=="unresolved_no_callable_core"
        fail("tree",a,"--containment-coverage","--out",out)
        # FST selected subset monomorphic, and singleton diversity is undefined.
        write(["A"*100]+["C"+"A"*99]*4);run("c","--aligned",f,a)
        z=js("fst",a,"--pop1","1,2","--pop2","3,4","--win",100,"--out",out)
        assert z["polymorphic_sites"]==0 and z["hudson_fst"] is None and z["d_xy"]==0
        z=js("fst",a,"--pop1","0","--pop2","1,2","--win",100,"--out",out)
        assert z["hudson_fst"] is None and z["pi_pop1"] is None and z["pi_pop2"]==0
        assert list(csv.DictReader(out.open(),delimiter="\t"))[0]["pi_pop1"]=="NA"
        # Root ACGT; record1 reverse-complement root position zero, repeat it,
        # record2 copies from that repeated region in reverse orientation.
        archive(a,[[(0,"ACGT",4,[])],[(2,0,1,[]),(5,1,3,[])],[(2,5,1,[])]],cap=100)
        run("coverage",a,"--provenance",out)
        byrow={i:[] for i in range(3)}
        for x in csv.DictReader(out.open(),delimiter="\t"):
            for j in range(int(x["out_end"])-int(x["out_start"])):
                byrow[int(x["record_idx"])].append((int(x["root_first"])+j*int(x["step"]),int(x["strand"]),int(x["xor_mask"])))
        assert byrow[0]==[(i,1,0) for i in range(4)]
        assert byrow[1]==[(0,-1,0)]*4 and byrow[2]==[(0,1,0)],byrow
    print(f"STRENGTHENING ORACLE PASSED: {pairs} complete cross-mode search comparisons; PCR/qbench parity, NA sketches, trust propagation, native labels, tree gate, FST and strand-preserving tandem provenance.")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--bin",required=True);a=p.parse_args()
    test(str(Path(a.bin).resolve()))
