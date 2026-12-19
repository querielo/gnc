"""Independent decoder-string, group-kernel and mixed-density acceptance tests."""
import argparse,csv,json,random,subprocess,tempfile
from pathlib import Path
from test_anchor_projection import archive
from test_referee_adversarial import naive_canonical_minhash

def test(b):
    def run(*args):return subprocess.check_output([b,*map(str,args)],text=True)
    def js(*args):return json.loads(run(*args))
    def matrix(p):return [r[1:] for r in list(csv.reader(p.open(),delimiter="\t"))[1:]]
    def write(p,rows):p.write_text("".join(f">S{i}\n{x}\n" for i,x in enumerate(rows)))
    def table(p):return list(csv.DictReader(p.open(),delimiter="\t"))
    rng=random.Random(92043)
    count=0
    with tempfile.TemporaryDirectory() as td:
        w=Path(td);a=w/"a.gnc";f=w/"a.fa";o=w/"out.tsv";side=w/"pairs.tsv";dec=w/"decoded.fa"
        # Independent generation: copy/tandem from previously emitted arena,
        # record 1 is a single copy of the complete root.
        for ops in [[(0,"AN",2,[]),(1,0,2,[]),(1,2,2,[])],
                    [(0,"AN",2,[]),(5,2,4,[])],
                    [(0,"ACNN",4,[]),(2,0,4,[]),(5,3,7,[])]]:
            l=sum(x[2] for x in ops)
            archive(a,[ops,[(1,0,l,[])]],cap=10000)
            run("d",a,dec)
            rows=dec.read_text().splitlines()[1::2]
            expected=sum(c in "ACGT" for c in rows[0])
            assert js("coverage",a)["sample_unique_bp"]==[expected]*2
            count+=1
        for trial in range(60):
            root="".join(rng.choices("ACGTN",k=8));ops=[(0,root,len(root),[])]
            for _ in range(9):
                op=rng.choice([0,1,2,5])
                if op==0:
                    x="".join(rng.choices("ACGTN",k=rng.randint(1,8)));ops.append((op,x,len(x),[]));root+=x
                elif op==5:
                    period=rng.randint(1,min(10,len(root)));l=rng.randint(1,15);motif=root[-period:]
                    ops.append((op,period,l,[]));root+=(motif*((l+period-1)//period))[:l]
                else:
                    l=rng.randint(1,min(10,len(root)));pos=rng.randrange(len(root)-l+1)
                    x=root[pos:pos+l]
                    if op==2:x=x.translate(str.maketrans("ACGT","TGCA"))[::-1]
                    ops.append((op,pos,l,[]));root+=x
            archive(a,[ops,[(1,0,len(root),[])]],cap=10000)
            run("d",a,dec);assert dec.read_text().splitlines()[1::2]==[root]*2
            expected=sum(c in "ACGT" for c in root)
            assert js("coverage",a)["sample_unique_bp"]==[expected]*2,(ops,root)
            count+=1
        # Root admission skips first operation; later arena indexes are not root indexes.
        archive(a,[[(0,"CCCCCCCC",8,[]),(0,"AN",2,[]),(1,0,2,[])],[(1,2,2,[])]],cap=4)
        run("d",a,dec); assert dec.read_text().splitlines()[1::2]==["CCCCCCCCANAN","AN"]
        c=js("coverage",a,"--out",o)
        assert c["sample_unique_bp"]==[10,1] and c["callable_bp"]==1
        assert o.read_text()=="start\tend\n10\t11\n"
        count+=1
        # A long genome vs short containment; explicit directional coverage.
        ref="".join(rng.choices("ACGT",k=100000));write(f,[ref,ref[:100]])
        run("c","--max",f,a)
        assert js("ani",a,"--pair-coverage",side)["valid_pairs"]==0
        row=table(side)[0];assert int(row["callable_bp"])==100 and float(row["frac_i"])==.001 and float(row["frac_j"])==1
        assert js("ani",a,"--containment-coverage")["mean_ani_pct"]==100
        assert js("cluster",a,"--threshold",0)["num_clusters"]==2
        # All N in every strict summary and per-window output.
        write(f,["N"*100]*4);run("c","--aligned",f,a)
        assert js("regions",a,"--type","conserved","--min-len",1,"--out",o)["num_regions"]==0
        js("window",a,"--size",100,"--out",o);row=table(o)[0]
        assert row["pi"]==row["theta_w"]==row["tajimas_D"]=="NA" and row["callable_bp"]=="0"
        js("fst",a,"--pop1","0,1","--pop2","2,3","--win",100,"--out",o);row=table(o)[0]
        assert row["hudson_fst"]==row["d_xy"]==row["pi_pop1"]==row["pi_pop2"]=="NA"
        # Bridge, no direct overlap: choose B as fully defined medoid, unknown diameter.
        write(f,["A"*50+"N"*50,"A"*100,"N"*50+"A"*50]);run("c","--aligned",f,a)
        assert js("coverage",a)["sample_unique_bp"]==[50,100,50]
        c=js("cluster",a,"--threshold",0,"--out",o)["clusters"][0]
        assert c["medoid"]==1 and c["max_intra_dist"] is None
        # Non-comparable pairwise cores: tree must be unresolved.
        write(f,["A"*100+"N"*100+"A"*100,"A"*200+"N"*100,"N"*100+"A"*100+"C"*100])
        run("c","--aligned",f,a);js("dist",a,"--out",o)
        assert matrix(o)==[["0","0","100"],["0","0","0"],["100","0","0"]]
        assert js("tree",a,"--out",o)["tree_method"]=="unresolved_no_callable_core"
        # Exact missing-aware joint counts and distances for every pair, including
        # multi-allelic groups, N roots rescued in carriers, and >64 records.
        pair_checks=0
        for m,l in [(2,9),(7,21),(65,47),(130,19),(11,70)]:
            root="".join(rng.choices("ACGTN",k=l));rows=[root]
            for i in range(1,m):
                rows.append("".join(rng.choice("ACGTN") if rng.random()<.55 else ch for ch in root))
            write(f,rows);run("c","--aligned",f,a)
            for policy in ["acgt","exact","iupac"]:
                valid=lambda ch:policy=="exact" or ch!="N"
                expected=[sum(valid(x) for x in row) for row in rows]
                cp=js("coverage",a,"--missing-policy",policy)
                assert cp["sample_unique_bp"]==expected
                assert cp["callable_bp"]==sum(all(valid(row[p]) for row in rows) for p in range(l))
                js("dist",a,"--missing-policy",policy,"--min-callable-frac",0,"--out",o,"--pair-coverage",side)
                mat=matrix(o);records=iter(table(side))
                for i in range(m):
                    for j in range(i+1,m):
                        pair=[(x,y) for x,y in zip(rows[i],rows[j]) if valid(x) and valid(y)]
                        c=len(pair);d=sum(x!=y for x,y in pair)
                        assert mat[i][j]==mat[j][i]==(str(d) if c else "NA"),(i,j,policy,mat[i][j],d)
                        report=next(records);assert int(report["callable_bp"])==c and int(report["defined"])==int(c>0)
                        pair_checks+=1
        # Unequal patch density: hybrid selects sparse records only, arrays exactly match.
        l=12000;root="".join(rng.choices("ACGT",k=l));rows=[root]
        for i in range(12):
            x=list(root)
            for j in rng.sample(range(l),1 if i<11 else l//5):x[j]=rng.choice("ACGT".replace(x[j],""))
            rows.append("".join(x))
        write(f,rows);run("c","--aligned",f,a)
        meta=js("sketch",a,"-k",21,"-s",100,"--out",o)
        assert meta["sketch_strategy"]=="hybrid_prefix_virtual",meta
        got=json.loads(o.read_text())
        assert [x["hashes"] for x in got["sketches"]]==naive_canonical_minhash(rows,k=21,s=100)
        print(f"ATTACK ORACLE PASSED: {count} structural archives, {pair_checks} pairwise kernel checks, all-unknown, asymmetric coverage, bridge cluster, nonmetric tree, hybrid sketches.")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--bin",required=True);test(str(Path(p.parse_args().bin).resolve()))
