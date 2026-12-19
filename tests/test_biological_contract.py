#!/usr/bin/env python3
"""Independent regression cases for the revised query and native-file contracts."""
import argparse, csv, gzip, hashlib, io, json, math, random, struct, subprocess, tempfile
from pathlib import Path

p=argparse.ArgumentParser()
p.add_argument("--bin",required=True)
bin=str(Path(p.parse_args().bin).resolve())
def run(*args,fail=False):
    r=subprocess.run([bin,*map(str,args)],capture_output=True,text=True)
    if fail:
        assert 0<r.returncode<128,(args,r.returncode,r.stdout,r.stderr)
        return r
    assert r.returncode==0,(args,r.returncode,r.stdout,r.stderr)
    return r
def js(*args):return json.loads(run(*args).stdout)
def panel(t,name,seqs,aligned=True):
    fa=t/(name+".fa"); arc=t/(name+".gnc")
    fa.write_text("".join(f">S{i}\n{x}\n" for i,x in enumerate(seqs)))
    run("c",fa,arc,"--aligned" if aligned else "--no-panel")
    return arc
def cf(out,*paths,fail=False):
    listing=out.with_suffix(".list")
    listing.write_text("".join(str(f)+"\n" for f in paths))
    return run("cf","-I",listing,out,fail=fail)
def little(n):return struct.pack("<Q",n)
with tempfile.TemporaryDirectory() as td:
    t=Path(td)
    # Native exactness with two differently named files; verify independently
    # hashes the documented framed file collection, including case and layout.
    f=t/"a.fa"; f.write_bytes(b">a\r\nAcG\n\n>second\nTt")
    g=t/"b.fa"; g.write_bytes(b">a_b\nNN\n")
    arc=t/"native.gnc";cf(arc,f,g)
    d=t/"decoded";run("df",arc,d)
    assert (d/f.name).read_bytes()==f.read_bytes() and (d/g.name).read_bytes()==g.read_bytes()
    h=hashlib.sha256(little(2))
    for src in (f,g):
        name=src.name.encode();data=src.read_bytes()
        h.update(little(len(name))+name+little(len(data))+data)
    v=js("verify",arc)
    assert v["native_metadata_verified"] and v["native_content_sha256"]==h.hexdigest(),v
    # Collision detected before output, including compressed-suffix collision.
    dup=t/"dup";dup.mkdir();same=dup/f.name;same.write_bytes(b">x\nC\n")
    bad=t/"bad.gnc"
    cf(bad,f,same,fail=True);assert not bad.exists()
    gz=t/"a.fa.gz";gz.write_bytes(gzip.compress(f.read_bytes()))
    cf(bad,f,gz,fail=True);assert not bad.exists()
    if Path("back\\slash.fa").name == "back\\slash.fa":
        unsafe=t/"back\\slash.fa";unsafe.write_bytes(b">x\nA\n")
        cf(bad,unsafe,fail=True)
    # Handcrafted legacy wrappers independent of the native encoder. A
    # syntactically valid core cannot make a malformed layout valid.
    from test_anchor_projection import archive as raw_core, vint
    core=t/"core.raw"
    raw_core(core,[[(0,"ACGT",4,[])],[(0,"TGCA",4,[])]])
    def file_meta(name,length=4,count=1,newline=1):
        nb=name.encode();header=b">r\n"
        return vint(len(nb))+nb+vint(1)+vint(len(header))+header+vint(1)+vint(length)+bytes([newline])+vint(count)
    def wrap(meta):
        cb=core.read_bytes()
        bad.write_bytes(b"GNC\0\3\0"+vint(len(meta))+vint(len(meta))+vint(len(cb))+meta+cb)
    for malformed in (vint(2)+file_meta("back\\slash.fa")+file_meta("b.fa"),
                      vint(2)+file_meta("same.fa")+file_meta("same.fa"),
                      vint(2)+file_meta("a.fa",3)+file_meta("b.fa"),
                      vint(2)+file_meta("a.fa",4,0)+file_meta("b.fa"),
                      vint(2)+file_meta("a.fa")+file_meta("b.fa")+b"\0"):
        wrap(malformed)
        run("verify",bad,fail=True)
        dst=t/"invalid_out";run("df",bad,dst,fail=True)
        assert not dst.exists()
    # Reject symlinks. Windows without link privileges still checks non-file targets.
    victim=t/"victim";victim.write_text("untouched")
    (d/f.name).unlink()
    try:
        (d/f.name).symlink_to(victim)
    except OSError as error:
        if getattr(error, "winerror", None) != 1314:
            raise
        (d/f.name).mkdir()
    run("df",arc,d,fail=True);assert victim.read_text()=="untouched"
    # Preserve real safe labels over their sanitized colliders.
    names=t/"names.fa";names.write_text('>a"b\nACGT\n>a_b\nACGT\n>x\nACGT\n>x\nACGT\n>x_1\nACGT\n')
    a=t/"names.gnc";cf(a,names)
    label_out=t/"labels.tsv";run("ani",a,"--out",label_out);labels=label_out.read_text()
    assert "a_b__0" in labels and "a_b" in labels,labels
    meta=t/"conflict.tsv";meta.write_text("id\tgroup\n@0\tcase\n@0\tctrl\n@1\tctrl\n")
    run("gwas",a,"--meta",meta,"--col","group","--case-val","case",fail=True)
    # Root change cannot alter the allele-versus-rest hypothesis family of
    # the same aligned observations. Exact hypergeometric probability:
    # five A cases vs zero A controls -> 2 / choose(10,5).
    seq=["A"]*5+["C"]*3+["G"]*2
    orders=[list(range(10)),[5,0,1,2,3,4,6,7,8,9],[8,0,1,2,3,4,5,6,7,9]]
    data=[]
    for j,order in enumerate(orders):
        a=panel(t,f"gwas{j}",[seq[i] for i in order])
        case=",".join(str(i) for i,x in enumerate(order) if x<5)
        ctrl=",".join(str(i) for i,x in enumerate(order) if x>=5)
        out=t/f"gwas{j}.tsv"
        z=js("gwas",a,"--cases",case,"--controls",ctrl,"--out",out)
        assert z["hypotheses_tested"]==3 and z["significant_fdr"]==1,z
        rows={r["allele"]:r for r in csv.DictReader(io.StringIO(out.read_text()),delimiter="\t")}
        assert math.isclose(float(rows["A"]["p_value"]),2/math.comb(10,5),rel_tol=1e-6)
        data.append(rows)
    assert data[0]==data[1]==data[2]
    # A missing nonselected row must not veto an explicitly selected core.
    # Select cases/controls excluding root, which is N.
    a=panel(t,"select",["NAA","AAA","AAA","CAA","CAA"])
    args=("--cases","1,2","--controls","3,4")
    assert js("gwas",a,*args)["hypotheses_tested"]==0
    z=js("gwas",a,*args,"--selected-core")
    assert z["callable_bp"]==3 and z["hypotheses_tested"]==2,z
    fargs=("--pop1","1,2","--pop2","3,4")
    assert js("fst",a,*fargs)["callable_bp"]==2
    z=js("fst",a,*fargs,"--selected-core")
    assert z["callable_bp"]==3 and z["fixed_differences"]==1 and z["hudson_fst"]==1,z
    # Biallelic LD is invariant to swapping the reference allele; tri-allelic
    # sites are not silently collapsed to a root-dependent binary trait.
    a=panel(t,"ldmulti",["AAA","AAA","CCA","CCG","GCG","GCG"])
    z=js("ld",a)
    assert z["multiallelic_excluded"]==1 and z["pairs_evaluated"]==1,z
    z=js("ld",a,"--collapse-alternates")
    assert z["multiallelic_excluded"]==0 and z["pairs_evaluated"]==3,z
    r=random.Random(822931); total_hypotheses=0
    for trial in range(24):
        seq=["".join(r.choices("ACGTN",weights=[5,5,5,5,1],k=21)) for _ in range(10)]
        cases=set(range(1,5));controls=set(range(5,9))
        expected={}
        def pexact(a,c):
            v=a+c;lo=max(0,v-4);hi=min(4,v)
            nums=[math.comb(4,x)*math.comb(4,v-x) for x in range(lo,hi+1)]
            return sum(n for n in nums if n<=nums[a-lo])/math.comb(8,v)
        selected=cases|controls
        call=[p for p in range(21) if all(seq[i][p]!="N" for i in selected)]
        for p in call:
            for allele in "ACGT":
                a=sum(seq[i][p]==allele for i in cases);c=sum(seq[i][p]==allele for i in controls)
                if 0<a+c<8:expected[p,allele]=(a,c,pexact(a,c))
        ranked=sorted(expected,key=lambda k:expected[k][2]);q=1.;qvals={}
        for rank,key in reversed(list(enumerate(ranked,1))):
            q=min(q,expected[key][2]*len(ranked)/rank);qvals[key]=q
        total_hypotheses+=len(expected)
        for root in (0,5):
            order=[root]+[i for i in range(10) if i!=root]
            a=panel(t,f"random{trial}_{root}",[seq[i] for i in order])
            cs=",".join(str(i) for i,x in enumerate(order) if x in cases)
            ct=",".join(str(i) for i,x in enumerate(order) if x in controls)
            out=t/"random.tsv";z=js("gwas",a,"--cases",cs,"--controls",ct,"--selected-core","--out",out)
            assert z["callable_bp"]==len(call) and z["hypotheses_tested"]==len(expected)
            seen=set()
            for row in csv.DictReader(io.StringIO(out.read_text()),delimiter="\t"):
                key=(int(row["pos"]),row["allele"]);seen.add(key)
                ac,cc,pv=expected[key]
                assert int(row["case_alt"])==ac and int(row["ctrl_alt"])==cc
                assert math.isclose(float(row["p_value"]),pv,rel_tol=1e-6)
                assert math.isclose(float(row["fdr_q"]),qvals[key],rel_tol=1e-6)
            assert seen==set(expected)
    print(f"PASS: 24 randomized panels, 48 root choices, {2*total_hypotheses} independently enumerated Fisher/BH hypotheses")
    # No tested sites / no eligible LD pair: undefined rather than zero.
    a=panel(t,"constant",["ATAT"]*4)
    assert js("ld",a)["overall_mean_r2"] is None
    assert js("gwas",a,"--cases","0,1","--controls","2,3")["min_p_value"] is None
    run("gwas",a,"--cases","0,1","--controls","2,3","--alpha","nan",fail=True)
    run("ld",a,"--min-maf","nan",fail=True)
    # IUPAC T and U are equivalent masks; no doubled reverse complement.
    for aligned in (False,True):
        a=panel(t,"pal"+str(aligned),["ATAT"]*4,aligned)
        x=js("search",a,"AT","--rc","--search-policy","iupac")
        y=js("search",a,"AU","--rc","--search-policy","iupac")
        assert x["results"]==y["results"] and x["results"][0]["total_occ"]==8,(x,y)
        z=js("search",a,"AT","--max-hits","0")
        assert z["total_occurrences"]==8 and not z["hits"],z
        z=js("search",a,"AT","--max-hits","1")
        assert z["total_occurrences"]==8 and len(z["hits"])==1,z
print("PASS: native file framing and collision safety; labels, phenotypes, root-invariant GWAS, selected core, nulls and bounded IUPAC search")
